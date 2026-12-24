# ******************************************************************************
# *
# * Authors:     Yunior C. Fonseca Reyna
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# ******************************************************************************
import glob
import json
import logging
import shutil
import traceback
from collections import defaultdict
from os.path import join, abspath, exists, basename, realpath
import xml.etree.ElementTree as eTree
import emtools.metadata
import numpy as np
from scipy.spatial import cKDTree
from pwem.convert.headers import fixVolume
from pwem.objects import VolumeMask, FSC
from pyworkflow import BETA
import pyworkflow.protocol.params as params
from pyworkflow.object import Integer, Set, Float
from pyworkflow.protocol import GPU_LIST
from pyworkflow.utils import Message, removeBaseExt, redStr, makePath, copyFile, createLink, cleanPath, cyanStr, \
    yellowStr
from reliontomo.convert import convert50_tomo, readSetOfPseudoSubtomograms
from reliontomo.objects import createSetOfRelionPSubtomograms
from tomo.objects import CTFTomoSeries, CTFTomo, SetOfCTFTomoSeries, AverageSubTomogram, TiltSeries
from warp.constants import MTOOLS, TILTSERIES_SETTINGS, CREATE_POPULATION, CREATE_SOURCE, M_RESULT_FOLDER, \
    CREATE_SPECIES, MCORE, WARP_TOOLS, TILTSERIES_FOLDER, TOMOSTAR_EXT, \
    MATCHING_PROCESSING_SPECIES_PATTERN, PROCESSING_SPECIES_PARTICLES, MATCHING_FOLDER, RLN_COORDINATE_X, \
    RLN_COORDINATE_Y, RLN_COORDINATE_Z, RLN_ANGLE_ROT, RLN_ANGLE_TILT, RLN_ANGLE_PSI, RLN_RAMDOM_SUBSET, \
    RLN_MICROGRAPH_NAME, RLN_SOURCE_HASH, RELION_FOLDER, MATCHING_PARTICLES_STAR, \
    MATCHING_TOMOGRAMS_STAR, OUTPUT_RELION_PARTICLES, TS_EXPORT_PARTICLES, PROCESSING_SPECIES_AVERAGE, \
    PROCESSING_SPECIES_HALF1, PROCESSING_SPECIES_HALF2, OUPUT_AVERAGE_SUBTOMOGRAM, PROCESSING_SPECIES_SPECIES, \
    PROCESSING_SPECIES_MASK, OUTPUT_MASK_SUBTOMOGRAM, SPECIES_FOLDER, OUTPUT_CTF_SERIES, TOMOSTAR_FOLDER, \
    OUTPUT_FSCS, PROCESSING_SPECIES_FSC, \
    TILTIMAGES_FOLDER, FRAMESERIES_FOLDER, RESAMPLE_TRAJECTORIES, ESTIMATE_WEIGHTS, M_SOURCE_NAME, M_REFINEMENT_TEMP, M_WEIGHTS_FSC_PATTERNS
from warp.protocols.protocol_base_tomo import ProtWarpTomoBase
from warp.utils import parseCtfXMLFile, extractGlobalResolution, modifyStarFileMultiTable, copyWarpSettings, \
    copyWarpTsXml, readWarpSettingsTomoDims, readWarpTsMoviePaths, readWarpTsGeometry, writeWarpTiltImages, \
    getWarpTiltImageName, readWarpSettingsPixelSize, readWarpSpeciesPixelSize, readWarpSpeciesFsc, M_FSC_COLUMNS, \
    copyWarpGain, readSourceHashes, scaleWarpSpeciesResolution, readWarpSpeciesDiameter, readWarpSpeciesTemporalSamples

logger = logging.getLogger(__name__)

# Estimate weights before refining (continuation runs)
WEIGHTS_NO = 0
WEIGHTS_PER_SERIES = 1
WEIGHTS_PER_TILT = 2
WEIGHTS_CHOICES = ['No', 'Per tilt-series', 'Per tilt, averaged over all series']
WEIGHTS_ARGS = {WEIGHTS_PER_SERIES: '--resolve_items', WEIGHTS_PER_TILT: '--resolve_frames'}
PROCESSING_POPULATION = 'processing.population'
# Copy of the files MCore rewrites, taken before the refinement (refinementStep)
PRE_REFINEMENT_FOLDER = 'pre_refinement'
# Change of the species resolution to repeat a refinement that did nothing (refinementStep)
NULL_REFINEMENT_FACTOR = 1.003
# Movie name -> tilt image name of each tilt-series, once the project uses the tilt movies
TILT_MOVIES_MAP = 'tilt_movies.json'
# checkSetupStep: M's first reconstruction may be at most this many times worse (in Å)
# than the input half-maps. A wrong conversion (handedness, coordinates, volume size,
# alignment) gives a much worse map or noise; a correct one gives about the same or better.
SETUP_RESOLUTION_TOLERANCE = 1.5


class ProtWarpMHigResolutionRefinement(ProtWarpTomoBase):
    """
    High Resolution Refinements in M
    More info:
        https://warpem.github.io/warp/user_guide/warptools/quick_start_warptools_tilt_series/#initial-3d-refinement-in-relion
    """

    _label = 'M high resolution refinement'
    _devStatus = BETA
    _references = ['Tegunov2021']

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        # Global resolution (Å) of the input half-maps (create_species) and of M's
        # reconstruction with the imported geometry (MCore --iter 0), see checkSetupStep
        self.inputResolution = Float()
        self.setupResolution = Float()
        # Global resolution (Å) of the refined species (createOutputAverage)
        self.globalResolution = Float()

    # --------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        form.addSection(Message.LABEL_INPUT)
        form.addParam("inputFromMProtocol", params.BooleanParam, default=False,
                      label="Input from M protocol?",
                      help='No: first M run, from a Warp export particles run and the RELION '
                           'particles, reference and mask it exported.\n'
                           'Yes: continue from a previous M run (a new refinement round). This '
                           'run copies its Warp project, species included, and leaves it '
                           'untouched. The previous run must have finished its refinement.')

        form.addParam("inputToMProtocol", params.PointerParam, default=None,
                      pointerClass="ProtWarpMHigResolutionRefinement",
                      label="M protocol",
                      help='Previous M high resolution refinement run to continue from. It must '
                           'have finished its refinement (it has the output map) and must not be '
                           'running.',
                      condition='inputFromMProtocol')

        form.addParam('exportProt',
                      params.PointerParam,
                      pointerClass='ProtWarpExportParticles',
                      condition='not inputFromMProtocol',
                      label='Warp export particles run',
                      help='Run of "Export particles" (Warp) that exported the particles refined '
                           'here. M uses its Warp project: the settings (pixel size and the volume '
                           'the particles were placed in), and each tilt-series XML with the CTF, '
                           'the defocus handedness and the alignment. Its input tilt-series are '
                           'used to write the tilt images M reads.')

        form.addParam('replaceSpecies', params.BooleanParam, default=False,
                      condition='inputFromMProtocol',
                      label='Replace the particles?',
                      help="Yes: keep the tilt-series refined by the previous M run (warping, "
                           "stage angles, CTF, weights) but replace its species with the particles, "
                           "reference and mask introduced here. Use it to come back to M after "
                           "classifying or refining in RELION the particles exported by that M run "
                           "(or by a later one that didn't refine the tilt-series).\n\n"
                           "Their half-sets (rlnRandomSubset) must be the ones of the exported "
                           "particles, and the reference must have been reconstructed with them.")

        form.addParam('newMask', params.PointerParam, pointerClass='VolumeMask, Volume',
                      condition='inputFromMProtocol and not replaceSpecies',
                      allowsNull=True,
                      expertLevel=params.LEVEL_ADVANCED,
                      label='New mask (opt)',
                      help='Continue with another mask, e.g. of one subunit for a focused refinement. '
                           'Everything else is kept from the previous M run. For a focused '
                           'refinement, refine only the image warp and the particle poses.')

        form.addParam('keepParticles', params.PointerParam,
                      pointerClass='RelionSetOfPseudoSubtomograms',
                      condition='inputFromMProtocol and not replaceSpecies',
                      allowsNull=True,
                      expertLevel=params.LEVEL_ADVANCED,
                      label='Keep only these particles (opt)',
                      help='Continue only with the particles of the previous M run that are also in '
                           'this set, e.g. the good classes of a RELION 3D classification of the '
                           'particles exported by a previous M run. They are matched by position '
                           '(closest one, up to a quarter of the particle diameter). The poses, the '
                           'half-sets and the rest of the project are the ones of the previous run.')

        form.addParam('inReParticles', params.PointerParam,
                      condition='not inputFromMProtocol or replaceSpecies',
                      pointerClass='RelionSetOfPseudoSubtomograms',
                      label='Relion pseudosubtomograms',
                      help='Relion set of pseudoSubtomograms')

        form.addParam('averageSubtomogram', params.PointerParam, pointerClass='Volume',
                      pointerCondition='hasHalfMaps',
                      condition='not inputFromMProtocol or replaceSpecies',
                      default=None,
                      label='Reference volume',
                      help='Average subtomogram with half maps')

        form.addParam('refMask', params.PointerParam, pointerClass='VolumeMask, Volume',
                      condition='not inputFromMProtocol or replaceSpecies',
                      default=None,
                      label='Mask',
                      help='Path to a tight binary mask file. M will automatically expand and smooth it based on '
                           'current resolution')

        form.addSection("Species")
        form.addParam('speciesFromPreviousRun', params.LabelParam,
                      condition='inputFromMProtocol',
                      label='The species (reference, mask, diameter, symmetry, temporal samples, '
                            'pixel size and denoiser choice) is the one of the previous M run. '
                            'Its temporal samples can be changed below (advanced).')
        form.addParam('resampleTemporalSamples', params.IntParam, default=None,
                      allowsNull=True,
                      expertLevel=params.LEVEL_ADVANCED,
                      condition='inputFromMProtocol',
                      label='Resample temporal samples',
                      help="Change the number of temporal samples of the particle pose "
                           "trajectories before refining (MTools resample_trajectories --samples), "
                           "so that M refines how each particle's position and orientation change "
                           "through the tilt-series (along the accumulated dose). Usually between "
                           "1 (small particles) and 3 (very large particles). Empty = keep the "
                           "previous run's.\n\n"
                           "In Warp's tutorial it is the last step (2 samples, 3.0 to 2.9 Å), "
                           "after the CTF, stage angles and weights have converged, combined with "
                           "image warp, particle poses, stage angles, magnification, Cs, defocus "
                           "and Zernike 3rd order. The resampled species is this run's copy, so "
                           "later continuations keep the new value.")
        form.addParam('diameter', params.IntParam, default=None,
                      allowsNull=True,  # Required: checked in _validate, with a clear message
                      condition='not inputFromMProtocol or replaceSpecies',
                      important=True,
                      label='Molecule diameter (Å)',
                      help='Molecule diameter in Angstrom.')
        form.addParam('symmetry', params.StringParam, default='C1',
                      condition='not inputFromMProtocol or replaceSpecies',
                      label='Symmetry',
                      help='Default: C1. Symmetry of the template, e.g. C1, D7, O')
        form.addParam('temporal_samples', params.IntParam, default=1,
                      expertLevel=params.LEVEL_ADVANCED,
                      condition='not inputFromMProtocol or replaceSpecies',
                      label='Temporal samples',
                      help="Number of temporal samples in each particle pose's trajectory. Usually "
                           "1 in the first run; it can be raised later in a continuation run "
                           "(Resample temporal samples).")
        form.addParam('angpix_resample', params.FloatParam, default=None,
                      expertLevel=params.LEVEL_ADVANCED,
                      condition='not inputFromMProtocol or replaceSpecies',
                      allowsNull=True,
                      label='Angpix resample',
                      help="Resample half-maps and masks to this pixel size.")
        form.addParam('lowpass', params.FloatParam, default=None,
                      allowsNull=True,
                      expertLevel=params.LEVEL_ADVANCED,
                      condition='not inputFromMProtocol or replaceSpecies',
                      label='Gaussian low-pass filter (Å)',
                      help="Optional low-pass filter (in Å), applied to both half-maps. Empty = "
                           "none.\n\n"
                           "The resolution create_species measures, which the setup check "
                           "compares M's first reconstruction with, is taken after this filter: "
                           "with a low-pass, the check compares with the filter's resolution "
                           "instead of the half-maps' real one, and becomes less strict.")
        form.addParam('stopOnBadSetup', params.BooleanParam, default=True,
                      expertLevel=params.LEVEL_ADVANCED,
                      condition='not inputFromMProtocol or replaceSpecies',
                      label='Stop if the setup check fails?',
                      help="Before refining, M reconstructs the species with the imported geometry "
                           "(MCore --iter 0) and compares it with the input half-maps. If it is "
                           f"more than {SETUP_RESOLUTION_TOLERANCE}x worse, the most likely cause is "
                           "a wrong conversion (handedness, coordinates, volume size, alignment) "
                           "and, if Yes, the protocol stops.\n\n"
                           "Set No to only warn and go on refining when the input half-maps were "
                           "obtained with a geometry that M can't import, so its first "
                           "reconstruction is expected to be worse: e.g. Relion particles after "
                           "the Bayesian polishing, whose per-particle trajectories are not "
                           "transferred to M. M then refines the geometry from the one imported.")
        form.addParam('useDenoiser', params.BooleanParam, default=False,
                      expertLevel=params.LEVEL_ADVANCED,
                      condition='not inputFromMProtocol or replaceSpecies',
                      label='Use the denoiser?',
                      help="Regularize the species maps with M's neural-network denoiser, trained "
                           "on the half-maps when the species is created and after each "
                           "refinement. If No (MTools create_species --dont_use_denoiser), the maps "
                           "are low-pass filtered to the best local resolution instead. The choice "
                           "is stored in the species, so it also applies to the refinements.\n\n"
                           "Warp 2.0.0dev41 with libtorch 2.12.1 (conda-forge) crashes when training "
                           "the denoiser (CUDA error: invalid argument in THSNN_UNet3D_forward); "
                           "keep No with that installation.")

        form.addSection("Refinement")
        form.addParam('iter', params.IntParam, default=None,
                      expertLevel=params.LEVEL_ADVANCED,
                      allowsNull=True,
                      label='Refinement sub-iterations',
                      help='Number of refinement sub-iterations. Empty = MCore default (3), '
                           'as in all Warp examples.')

        form.addParam('refine_particles', params.BooleanParam, default=True,
                      label='Refine particle poses',
                      help="Refine particle poses")

        form.addParam('refine_imagewarp', params.StringParam, default=None,
                      allowsNull=True,
                      label='Image warp grid',
                      help="Refine image warp with a grid of XxY dimensions. "
                           "Examples: leave blank = don't refine, '1x1', '6x4'")

        form.addParam('refine_volumewarp', params.StringParam, default=None,
                      allowsNull=True,
                      label='Volume warp grid',
                      help="Refine volume warp with a grid of XxYxZxT dimensions (tilt series "
                           "only): the 3D deformation of the sample along the exposure, which the "
                           "image warp can't model for particles overlapping in projection. T is "
                           "the temporal resolution. Examples: leave blank = don't refine, "
                           "'4x6x1x41', '8x8x2x10' (cellular sample in Tegunov et al. 2021)")

        form.addParam('refine_tiltmovies', params.BooleanParam, default=False,
                      condition='inputFromMProtocol',
                      expertLevel=params.LEVEL_ADVANCED,
                      label='Refine tilt movie alignments',
                      help="Refine the alignment of the frames of each tilt movie against the "
                           "reference (MCore --refine_tiltmovies). It needs a good reference: do "
                           "it once the other parameters have converged.\n\n"
                           "The tilt images become the averages of the Warp motion correction "
                           "run, without any later processing (e.g. X-rays or fiducials erasing).")

        form.addParam('tiltMoviesProt', params.PointerParam,
                      pointerClass='ProtWarpTSMotionCorr',
                      condition='inputFromMProtocol and refine_tiltmovies',
                      allowsNull=True,
                      label='Warp motion correction run',
                      help='Run of the Warp tilt-series motion correction that the tilt-series come '
                           'from: its movies, gain, frame alignments and averages are used. Not '
                           'needed if a previous M run of the chain already used the tilt movies.')

        form.addParam('refine_stageangles', params.BooleanParam, default=False,
                      label='Refine stage angles',
                      help="Refine the per-tilt stage angles of each tilt-series (tilt series "
                           "only). This is a global correction of the tilt-series geometry, "
                           "fitted against the reference: with a poor reference it can absorb "
                           "noise instead of correcting real errors.\n\n"
                           "Usually enabled in a continuation run (Input from M protocol), once "
                           "the particle poses and the CTF have converged, as in Warp's "
                           "tutorial. Keep it only if the FSC improves over the previous run.")

        form.addParam('ctf_defocus', params.BooleanParam, default=True,
                      label='Refine defocus',
                      help="Refine defocus using a local search")

        form.addParam('ctf_defocusexhaustive', params.BooleanParam, default=True,
                      condition='ctf_defocus',
                      label='Refine defocus more exhaustive',
                      help="Refine defocus using a more exhaustive grid search in the first "
                           "sub-iteration; only works in combination with ctf_defocus")

        form.addParam('ctf_minresolution', params.FloatParam, default=None,
                      allowsNull=True,
                      expertLevel=params.LEVEL_ADVANCED,
                      label='CTF refinement: minimum resolution (Å)',
                      help="Use only species with at least this resolution for the CTF refinement. "
                           "Empty = MCore default (8 Å).\n\n"
                           "MCore ignores the CTF options silently (including the exhaustive "
                           "defocus search) if the species has a worse resolution than this when "
                           "the refinement starts, as is usual in the first M run.")

        form.addParam('estimateWeights', params.EnumParam, default=WEIGHTS_NO,
                      choices=WEIGHTS_CHOICES, display=params.EnumParam.DISPLAY_COMBO,
                      condition='inputFromMProtocol',
                      label='Estimate weights before refining',
                      help="Estimate B-factor weights (Warp's EstimateWeights) from the per-series "
                           "FSCs of the previous M run, and apply them in this run's refinement "
                           "and reconstruction. They down-weight the data with less signal.\n\n"
                           "- Per tilt-series (--resolve_items): one weight per tilt-series, "
                           "e.g. for series with thicker ice, drift or a poorer alignment.\n"
                           "- Per tilt, averaged over all series (--resolve_frames): one weight per "
                           "tilt index, mostly the loss of signal with the accumulated dose.\n\n"
                           "The weights are stored in the tilt-series metadata, so later "
                           "continuations keep them (a new estimation replaces them). In Warp's "
                           "tutorial (apoferritin) they brought no gain; they matter for uneven "
                           "data. Keep them only if the FSC improves over the previous run.")

        form.addParam('weightsMinResolution', params.FloatParam, default=20,
                      expertLevel=params.LEVEL_ADVANCED,
                      condition=f'inputFromMProtocol and estimateWeights != {WEIGHTS_NO}',
                      label='Weights: minimum resolution (Å)',
                      help="Lowest resolution of the FSC considered when fitting the weights "
                           "(EstimateWeights --min_resolution).")

        group = form.addGroup('Higher-order CTF and optics',
                              expertLevel=params.LEVEL_ADVANCED,
                              help='Late-stage refinements, worth trying near the resolution '
                                   'limit in continuation runs. Add them one by one and keep '
                                   'each only if the FSC improves.')
        group.addParam('refine_mag', params.BooleanParam, default=False,
                       expertLevel=params.LEVEL_ADVANCED,
                       label='Refine anisotropic magnification',
                       help="Refine anisotropic magnification")

        group.addParam('ctf_phase', params.BooleanParam, default=False,
                       expertLevel=params.LEVEL_ADVANCED,
                       label='Refine phase shift',
                       help="Refine phase shift (phase plate data only)")

        group.addParam('ctf_cs', params.BooleanParam, default=False,
                       expertLevel=params.LEVEL_ADVANCED,
                       label='Refine spherical aberration',
                       help="Refine spherical aberration, which is also a proxy for pixel size")

        group.addParam('ctf_zernike2', params.BooleanParam, default=False,
                       expertLevel=params.LEVEL_ADVANCED,
                       label='Refine Zernike polynomials of 2nd order',
                       help="Refine Zernike polynomials of 2nd order (slow)")

        group.addParam('ctf_zernike3', params.BooleanParam, default=False,
                       expertLevel=params.LEVEL_ADVANCED,
                       label='Refine Zernike polynomials of 3rd order',
                       help="Refine Zernike polynomials of 3rd order (beam tilt, trefoil – fast)")

        group.addParam('ctf_zernike4', params.BooleanParam, default=False,
                       expertLevel=params.LEVEL_ADVANCED,
                       label='Refine Zernike polynomials of 4th order',
                       help="Refine Zernike polynomials of 4th order (slow)")

        group.addParam('ctf_zernike5', params.BooleanParam, default=False,
                       expertLevel=params.LEVEL_ADVANCED,
                       label='Refine Zernike polynomials of 5th order',
                       help="Refine Zernike polynomials of 5th order (fast)")

        form.addSection("Output")
        form.addParam('exportRelionParticles', params.BooleanParam, default=False,
                      label='Export the particles for RELION?',
                      help="Export M's refined particles as RELION 2D particle series "
                           "(WarpTools ts_export_particles) and register them as the "
                           "RelionParticles output, to continue in RELION. They are written at "
                           "the species pixel size with the box of the output map, and can take "
                           "a lot of disk: tens of GB for a few thousand particles at full "
                           "resolution.\n\n"
                           "If No, the protocol only outputs the map, the mask and the CTF. "
                           "Continuing in M (Input from M protocol) doesn't need these particles: "
                           "it takes the coordinates from the first M run's input particles.")

        form.addParam('exportBinning', params.FloatParam, default=1,
                      condition='exportRelionParticles',
                      expertLevel=params.LEVEL_ADVANCED,
                      label='Binning of the exported particles',
                      help="Binning relative to the output map: the pixel size is multiplied, and "
                           "the box divided, by this factor. E.g. 2 for a 3D classification, much "
                           "faster and with 4 times less disk than at full resolution.")

        # Threads = MCore worker processes per GPU, as in ProtWarpTSMotionCorr. It replaces
        # the --perdevice_refine option of older Warp versions, which MCore no longer
        # accepts. runProgram passes it as a repeated --devicelist with --perdevice 1, so
        # the workers are spread over the GPUs (see runProgram). The steps run serially,
        # so the threads aren't used for anything else.
        form.addParallelSection(threads=1, mpi=0)
        form.addHidden(GPU_LIST, params.StringParam, default='0',
                       label='Choose GPU IDs:', validators=[params.NonEmpty],
                       help='Space-separated list of GPU IDs to use for processing, e.g. "0 1 5". '
                            'Default: 0.')

    # --------------------------- INSERT steps functions ----------------------
    def _insertAllSteps(self):
        # Volume the particles were placed in by the export, in tilt-series pixels. M
        # takes it from the settings copied from the export (prepareProjectStep).
        x, y, z = readWarpSettingsTomoDims(self._getExportProt()._getTiltSeriesSettingsFn())
        self.x_dimension = Integer(x)
        self.y_dimension = Integer(y)
        self.tomo_thickness = Integer(z)

        if not self.inputFromMProtocol.get():
            self._insertFunctionStep(self.prepareProjectStep, needsGPU=False)
            for tsId in self._getExportTsIds():
                self._insertFunctionStep(self.writeTiltImagesStep, tsId, needsGPU=False)
            self._insertFunctionStep(self.writeParticlesStep, needsGPU=False)
            self._insertFunctionStep(self.createPopulationStep, needsGPU=False)
            self._insertFunctionStep(self.createSourcesStep, needsGPU=False)
            self._insertFunctionStep(self.createSpeciesStep, needsGPU=True)
            self._insertFunctionStep(self.checkSetupStep, needsGPU=True)
        else:
            self._insertFunctionStep(self.prepareMDataStep, needsGPU=False)
            if self.replaceSpecies.get():
                self._insertFunctionStep(self.removeSpeciesStep, needsGPU=False)
                self._insertFunctionStep(self.writeParticlesStep, needsGPU=False)
                self._insertFunctionStep(self.createPopulationStep, needsGPU=False)
                self._insertFunctionStep(self.createSourcesStep, needsGPU=False)
                self._insertFunctionStep(self.createSpeciesStep, needsGPU=True)
                self._insertFunctionStep(self.checkSetupStep, needsGPU=True)
            else:
                if self.keepParticles.get() is not None:
                    self._insertFunctionStep(self.filterParticlesStep, needsGPU=False)
                if self.newMask.get() is not None:
                    self._insertFunctionStep(self.changeMaskStep, needsGPU=True)
            if self.refine_tiltmovies.get() and self.tiltMoviesProt.get() is not None:
                self._insertFunctionStep(self.useTiltMoviesStep, needsGPU=False)
            if self.estimateWeights.get() != WEIGHTS_NO:
                self._insertFunctionStep(self.estimateWeightsStep, needsGPU=True)
            if self.resampleTemporalSamples.get():
                self._insertFunctionStep(self.resampleTrajectoriesStep, needsGPU=False)
        self._insertFunctionStep(self.refinementStep, needsGPU=True)
        self._insertFunctionStep(self.createOutputStep, needsGPU=False)
        self._insertFunctionStep(self.closeOutputStep, needsGPU=False)

    # --------------------------- STEPS functions -----------------------------
    def prepareProjectStep(self):
        """Set up the Warp project M runs on from the export's one: the settings and,
        per tilt-series, the .tomostar and the XML.

        The XML already holds everything M needs about the series: the Scipion CTF and
        the defocus handedness (written by the export), and the alignment (written by
        ts_import_alignments). It is copied, not linked, because M rewrites it after
        each refinement. Only the paths change; the settings keep the export's pixel
        size and volume size, which the particle positions depend on. The .tomostar is
        only listed by create_source: M reads the tilts from the XML."""
        logger.info(cyanStr(f">>> Preparing Warp project..."))
        exportProt = self._getExportProt()
        tsStarDir = self._getTsStarDir()
        tsDir = self._getTiltSeriesDir()
        makePath(tsStarDir, tsDir, self._getAveragesDir())
        copyWarpSettings(exportProt._getTiltSeriesSettingsFn(), self._getTiltSeriesSettingsFn(),
                         dataFolder=tsStarDir, processingFolder=tsDir)
        for tsId in self._getExportTsIds():
            copyFile(join(exportProt._getTsStarDir(), f'{tsId}{TOMOSTAR_EXT}'),
                             join(tsStarDir, f'{tsId}{TOMOSTAR_EXT}'))
            copyWarpTsXml(join(exportProt._getTiltSeriesDir(), f'{tsId}.xml'),
                          join(tsDir, f'{tsId}.xml'),
                          dataDirectory=tsStarDir)

    def writeTiltImagesStep(self, tsId: str):
        """Write the per-tilt images M reads (tiltimages/ and tiltimages/average/), for
        the tilts of the series' XML, from the export's input tilt-series."""
        logger.info(cyanStr(f">>> {tsId} - Writing the tilt images..."))
        try:
            ts = self._getInTsSet().getItem(TiltSeries.TS_ID_FIELD, tsId)
            tiltImages = self._getWarpTiltImages(ts)
            writeWarpTiltImages(ts, tiltImages, self._getTiltImagesDir(), self._getAveragesDir())
        except Exception as e:
            self._markFailed(tsId, f'Unable to write the tilt images with exception {e}.')

    def writeParticlesStep(self):
        if not self._getProjectTsIds():
            raise Exception('Failed to write the tilt images of all the tilt-series. Check the '
                            'log for the per-series errors.')
        logger.info(cyanStr(">>> Writing the input particles..."))
        writer = convert50_tomo.Writer()
        writer.pseudoSubtomograms2Star(self.getInputSetOfReParticles(), self._getExtraPath(), isWarp=True)
        self._checkParticleOrientations(self._getExtraPath('inParticles.star'))

    @staticmethod
    def _checkParticleOrientations(starFile: str):
        """Fail early if no particle has an orientation. M can't refine from identity poses,
        and without this check it only shows up as a bad resolution in checkSetupStep, after
        a full reconstruction. It happens when the coordinates given to the Warp export lost
        the refined angles, e.g. coordinates extracted with the generic 'extract 3D
        coordinates' protocol from RELION 5 particles whose refined angles are not stored in
        their transformation matrix."""
        angleCols = ('rlnAngleRot', 'rlnAngleTilt', 'rlnAnglePsi',
                     'rlnTomoSubtomogramRot', 'rlnTomoSubtomogramTilt', 'rlnTomoSubtomogramPsi')
        table = emtools.metadata.StarFile(starFile).getTable('particles')
        cols = [c for c in angleCols if c in table.getColumnNames()]
        for row in table:
            if any(abs(float(getattr(row, c))) > 1e-3 for c in cols):
                return
        raise Exception('None of the input particles has an orientation (all the Euler angles '
                        'are 0), so M cannot reconstruct the reference from them. The '
                        'coordinates given to the Warp export particles run most likely lost '
                        'the refined angles: for RELION 5 particles, get them with reliontomo\'s '
                        '"export 3D coordinates from Relion particles" rather than the generic '
                        '"extract 3D coordinates" protocol.')

    def createPopulationStep(self):
        logger.info(cyanStr(">>> Creating population..."))
        args = [
            f"--directory {self._getPopulationPath()}",
            "--name processing"
        ]
        self.runProgram(MTOOLS, CREATE_POPULATION, args)

    def createSourcesStep(self):
        logger.info(cyanStr(">>> Creating sources..."))
        args = [
            "--name", M_SOURCE_NAME,
            "--population", self._getProcessingPopulation(),
            "--processing_settings", self._getTiltSeriesSettingsFn()
        ]
        self.runProgram(MTOOLS, CREATE_SOURCE, args)

    def createSpeciesStep(self):
        logger.info(cyanStr(">>> Creating species..."))
        # A failed attempt leaves its species folder behind without adding it to the
        # population; getProcessingFolder takes the first one it finds, so remove them.
        cleanPath(*glob.glob(join(self._getPopulationPath(), SPECIES_FOLDER,
                                  MATCHING_PROCESSING_SPECIES_PATTERN)))
        averageSubTomoHalfMaps = self.averageSubtomogram.get().getHalfMaps(asList=True)
        mask = self.refMask.get().getFileName()
        voxelSize = self.averageSubtomogram.get().getSamplingRate()

        args = [
            f"--population {self._getProcessingPopulation()}",
            "--name processing_species",
            f"--diameter {self.diameter.get()}",
            f"--sym {self.symmetry.get()}",
            f"--temporal_samples {self.temporal_samples.get()}",
            f"--half1 {averageSubTomoHalfMaps[0]}",
            f"--half2 {averageSubTomoHalfMaps[1]}",
            f"--mask {mask}",
            f"--particles_relion {self._getExtraPath('inParticles.star')}",
            f"--angpix {voxelSize}"
        ]
        if self.lowpass.get() is not None:
            args.append(f"--lowpass {self.lowpass.get()}")
        if not self.useDenoiser.get():
            args.append("--dont_use_denoiser")
        if self.angpix_resample.get() is not None:
            args.append(f"--angpix_resample {self.angpix_resample.get()}")
        failedTsIds = sorted(set(self._getExportTsIds()) - set(self._getProjectTsIds()))
        if failedTsIds:
            # Their particles have no data source in the population (writeTiltImagesStep)
            logger.warning(yellowStr(f'The particles of {", ".join(failedTsIds)} are skipped: '
                                     f'their tilt images could not be written.'))
            args.append("--ignore_unmatched")

        self.runProgram(MTOOLS, CREATE_SPECIES, args, useGpu=True)
        # Resolution of the input half-maps, as measured by create_species: the
        # reference for checkSetupStep
        self.inputResolution.set(self._readSpeciesResolution())
        self._store(self.inputResolution)
        logger.info(cyanStr(f">>> Global resolution of the input half-maps: "
                            f"{self.inputResolution.get():.2f} Å"))

    def checkSetupStep(self):
        """Reconstruct the species with M's geometry before refining (MCore --iter 0:
        no optimization, only particle extraction and reconstruction), and stop if the
        result is clearly worse than the input half-maps. That is the sign of a wrong
        conversion of the particles or the tilt-series (handedness, coordinates, volume
        size, alignment), which a refinement would not fix."""
        logger.info(cyanStr(">>> Checking setup..."))
        args = [
            f"--population {self._getProcessingPopulation()}",
            "--iter 0",
        ]
        self.runProgram(MCORE, None, args, useGpu=True, perDevice=self.numberOfThreads.get())

        inRes = self.inputResolution.get()
        setupRes = self._readSpeciesResolution()
        self.setupResolution.set(setupRes)
        self._store(self.setupResolution)
        logger.info(cyanStr(f">>> Global resolution: input half-maps {inRes:.2f} Å, "
                            f"M reconstruction with the imported geometry {setupRes:.2f} Å"))
        if self.lowpass.get() is not None:
            logger.warning(yellowStr(f"The input half-maps were low-pass filtered at "
                                     f"{self.lowpass.get():g} Å (Gaussian low-pass filter): their "
                                     f"resolution above is the filter's, so this check is less "
                                     f"strict than without the filter."))
        if setupRes > SETUP_RESOLUTION_TOLERANCE * inRes:
            msg = (f"M's reconstruction with the imported geometry is at {setupRes:.2f} Å, "
                   f"much worse than the input half-maps ({inRes:.2f} Å; tolerance "
                   f"{SETUP_RESOLUTION_TOLERANCE}x). The particles are most likely not where "
                   f"M extracts them: check the defocus handedness and the Z inversion "
                   f"options of the export run, its volume size, and the tilt-series "
                   f"alignment.")
            if self.stopOnBadSetup.get():
                raise Exception(f"{msg} The refinement was not started.")
            logger.warning(yellowStr(f"{msg} Going on anyway, as requested (Stop if the setup "
                                     f"check fails? = No)."))

    def prepareMDataStep(self):
        """Continue from the previous M run: copy its Warp project so that this run
        refines its own population, species and per-series XMLs, and leaves the
        previous run's files (and the outputs built on them) untouched.

        Copied: the population and the species (m/; the population stores the source
        and species paths relative to itself), the source and the per-series XMLs as
        MCore left them (warp_tiltseries/), the .tomostar files and the settings. The
        settings and the XMLs are pointed to this run's folders: ts_export_particles
        reads the settings, and the XMLs locate the tilt images from the .tomostar
        folder (DataDirectory). The tilt images, read-only and as large as the
        tilt-series, are linked, not copied. What the previous run exported (relion/,
        matching/, particle series) is not copied: this run writes its own."""
        prevExtra = realpath(self.inputToMProtocol.get()._getExtraPath())
        logger.info(cyanStr(f">>> Copying the Warp project of the previous M run ({prevExtra})..."))
        # Start clean (also on a restart of this step)
        cleanPath(self._getExtraPath())
        makePath(self._getExtraPath())

        # MCore's working folder is not copied: MCore recreates it, and in a run that failed
        # during the refinement it holds large per-worker partial maps. Only the per-series
        # FSCs are kept, for EstimateWeights (estimateWeightsStep).
        shutil.copytree(join(prevExtra, M_RESULT_FOLDER), self._getPopulationPath(), symlinks=True,
                        ignore=shutil.ignore_patterns(M_REFINEMENT_TEMP))
        prevFscFiles = self._getWeightsFscFiles(join(prevExtra, M_RESULT_FOLDER))
        if prevFscFiles:
            makePath(self._getWeightsFscDir())
            for fscFile in prevFscFiles:
                copyFile(fscFile, join(self._getWeightsFscDir(), basename(fscFile)))

        tsStarDir = self._getTsStarDir()
        tsDir = self._getTiltSeriesDir()
        makePath(tsStarDir, tsDir)
        copyWarpSettings(join(prevExtra, TILTSERIES_SETTINGS), self._getTiltSeriesSettingsFn(),
                         dataFolder=tsStarDir, processingFolder=tsDir)
        for tomoStar in glob.glob(join(prevExtra, TOMOSTAR_FOLDER, f'*{TOMOSTAR_EXT}')):
            copyFile(tomoStar, join(tsStarDir, basename(tomoStar)))
        prevTsDir = join(prevExtra, TILTSERIES_FOLDER)
        for xmlFile in glob.glob(join(prevTsDir, '*.xml')):
            copyWarpTsXml(xmlFile, join(tsDir, basename(xmlFile)), dataDirectory=tsStarDir)
        for sourceFile in glob.glob(join(prevTsDir, '*.source')):
            copyFile(sourceFile, join(tsDir, basename(sourceFile)))
        # Earlier versions of the source (XML copies), kept by M's versioning
        prevVersions = join(prevTsDir, 'versions')
        if exists(prevVersions):
            shutil.copytree(prevVersions, join(tsDir, 'versions'), symlinks=True)

        # realpath: a chain of continuations links straight to the first run's images
        createLink(realpath(join(prevExtra, TILTIMAGES_FOLDER)), self._getTiltImagesDir())
        # Tilt movies: not linked, as M rewrites their metadata when it refines them
        if exists(join(prevExtra, TILT_MOVIES_MAP)):
            copyFile(join(prevExtra, TILT_MOVIES_MAP), self._getExtraPath(TILT_MOVIES_MAP))
            self.runJob('cp', f'-a --reflink=auto {join(prevExtra, FRAMESERIES_FOLDER)} '
                              f'{self._getExtraPath(FRAMESERIES_FOLDER)}')

    def changeMaskStep(self):
        """Create the species again with the new mask, from the half-maps, the particles and
        the settings of the previous one (MTools can't change the mask of a species)."""
        logger.info(cyanStr(">>> Changing the mask of the species..."))
        speciesFile = self._getProcessingSpeciesFile()
        root = eTree.parse(speciesFile).getroot()
        speciesParams = {node.get('Name'): node.get('Value') for node in root.findall('./Param')}
        oldDir = self._getExtraPath('previous_species')
        cleanPath(oldDir)
        shutil.move(self.getProcessingFolder(), oldDir)
        # Remove the species from the population, but keep the source
        population = self._getProcessingPopulation()
        tree = eTree.parse(population)
        speciesNode = tree.getroot().find('Species')
        for node in list(speciesNode):
            speciesNode.remove(node)
        tree.write(population, encoding='utf-8', xml_declaration=True)
        args = [
            f"--population {population}",
            "--name processing_species",
            f"--diameter {speciesParams['DiameterAngstrom']}",
            f"--sym {speciesParams['Symmetry']}",
            f"--temporal_samples {speciesParams['TemporalResolutionMovement']}",
            f"--half1 {join(oldDir, PROCESSING_SPECIES_HALF1)}",
            f"--half2 {join(oldDir, PROCESSING_SPECIES_HALF2)}",
            f"--mask {self.newMask.get().getFileName()}",
            f"--particles_m {join(oldDir, PROCESSING_SPECIES_PARTICLES)}",
            f"--angpix {speciesParams['PixelSize']}"
        ]
        if speciesParams.get('ApplyDenoising') != 'True':
            args.append("--dont_use_denoiser")
        self.runProgram(MTOOLS, CREATE_SPECIES, args, useGpu=True)
        logger.info(cyanStr(f">>> Global resolution with the new mask, before refining: "
                            f"{self._readSpeciesResolution():.2f} Å"))
        cleanPath(oldDir)

    def filterParticlesStep(self):
        """Keep in this run's copy of the species only the particles that are in the set
        introduced (keepParticles), matched by position."""
        logger.info(cyanStr(">>> Filtering the particles of the species..."))
        inSet = self.keepParticles.get()
        writer = convert50_tomo.Writer()
        writer.pseudoSubtomograms2Star(inSet, self._getExtraPath(), isWarp=True)
        sRate = inSet.getSamplingRate()
        selected = defaultdict(list)
        table = emtools.metadata.StarFile(self._getExtraPath('inParticles.star')).getTable('particles')
        for row in table:
            # Warp's coordinates are in pixels of the exported particles, from the corner of
            # its volume; the offsets refined by RELION are subtracted
            selected[removeBaseExt(row.rlnTomoName)].append(
                [float(getattr(row, f'rlnCoordinate{ax}')) * sRate - float(getattr(row, f'rlnOrigin{ax}Angst'))
                 for ax in 'XYZ'])
        starFile = join(self.getProcessingFolder(), PROCESSING_SPECIES_PARTICLES)
        maxDist = readWarpSpeciesDiameter(self._getProcessingSpeciesFile()) / 4
        with open(starFile, encoding='utf-8-sig') as f:
            lines = f.read().split('\n')
        columns = []
        header, rows, positions = [], [], defaultdict(list)
        for line in lines:
            values = line.split()
            if line.startswith('_wrp'):
                columns.append(values[0][1:])
            if line.startswith('_') or not columns or len(values) != len(columns):
                header.append(line)
                continue
            rowData = dict(zip(columns, values))
            position = [self._getTemporalMean(rowData, f'wrpCoordinate{ax}') for ax in 'XYZ']
            positions[removeBaseExt(rowData['wrpSourceName'])].append((len(rows), position))
            rows.append(line)
        keep = set()
        for tsId, items in positions.items():
            if tsId not in selected:
                continue
            tree = cKDTree([position for _, position in items])
            distances, indices = tree.query(np.array(selected[tsId]))
            keep.update(items[i][0] for dist, i in zip(distances, indices) if dist <= maxDist)
        nSelected = sum(len(v) for v in selected.values())
        logger.info(cyanStr(f">>> {len(keep)} particles kept of the {len(rows)} of the species "
                            f"({nSelected} introduced)"))
        if len(keep) < 0.9 * nSelected:
            raise Exception(f'Only {len(keep)} of the {nSelected} particles introduced match the '
                            f'positions of the previous M run: they do not seem to come from it.')
        with open(starFile, 'w', encoding='utf-8') as f:
            f.write('\n'.join([line for line in header if line.strip()] +
                              [rows[i] for i in sorted(keep)]) + '\n')

    def useTiltMoviesStep(self):
        """Make this run's project use the tilt movies instead of the tilt images: copy the
        frame-series metadata and averages of the Warp motion correction run, and point the
        tilt-series to them. The gain, needed to read the frames, is set in M's source."""
        if exists(self._getExtraPath(TILT_MOVIES_MAP)):
            logger.info(cyanStr(">>> The project already uses the tilt movies"))
            return
        logger.info(cyanStr(">>> Pointing the project to the tilt movies..."))
        mcProt = self.tiltMoviesProt.get()
        srcDir = mcProt._getExtraPath(FRAMESERIES_FOLDER)
        dstDir = self._getExtraPath(FRAMESERIES_FOLDER)
        makePath(join(dstDir, 'average'))
        moviesMap = {}
        tsMSet = mcProt.inputTSMovies.get()
        inTsSet = self._getInTsSet()
        for tsId in self._getProjectTsIds():
            tsM = tsMSet.getItem(TiltSeries.TS_ID_FIELD, tsId)
            movies = {tiM.getAcquisitionOrder(): tiM.getFileName() for tiM in tsM.iterItems(iterate=False)}
            ts = inTsSet.getItem(TiltSeries.TS_ID_FIELD, tsId)
            movieByImage = {getWarpTiltImageName(tsId, ti): movies[ti.getAcquisitionOrder()]
                            for ti in ts.iterItems(iterate=False)}
            xmlFile = join(self._getTiltSeriesDir(), f'{tsId}.xml')
            tomoStar = join(self._getTsStarDir(), f'{tsId}{TOMOSTAR_EXT}')
            texts = {}
            for fileName in (xmlFile, tomoStar):
                with open(fileName, encoding='utf-8-sig') as f:
                    texts[fileName] = f.read()
            moviesMap[tsId] = {}
            for imageName in [basename(p) for p in readWarpTsMoviePaths(xmlFile)]:
                movieFile = movieByImage[imageName]
                movieName = basename(movieFile)
                root = removeBaseExt(movieName)
                moviesMap[tsId][movieName] = imageName
                copyFile(join(srcDir, f'{root}.xml'), join(dstDir, f'{root}.xml'))
                copyFile(join(srcDir, 'average', f'{root}.mrc'), join(dstDir, 'average', f'{root}.mrc'))
                createLink(realpath(movieFile), join(dstDir, movieName))
                for fileName in texts:
                    texts[fileName] = texts[fileName].replace(f'../{TILTIMAGES_FOLDER}/{imageName}',
                                                              f'../{FRAMESERIES_FOLDER}/{movieName}')
            for fileName, text in texts.items():
                with open(fileName, 'w', encoding='utf-8') as f:
                    f.write(text)
        copyWarpGain(mcProt._getExtraPath(f'{FRAMESERIES_FOLDER}.settings'),
                     [self._getTiltSeriesSettingsFn()],
                     glob.glob(join(self._getTiltSeriesDir(), '*.source')))
        self._updateDataHashes()
        with open(self._getExtraPath(TILT_MOVIES_MAP), 'w') as f:
            json.dump(moviesMap, f)

    def _updateDataHashes(self):
        """M matches the particles with the tilt-series by a hash of the image files, which
        changes when the tilt images are replaced by the movies: the particles would be
        silently ignored. Get the new hashes from a temporary source, and replace the old
        ones in the source and the particles."""
        tmpDir = self._getExtraPath('hash_population')
        cleanPath(tmpDir)
        makePath(tmpDir)
        tmpSource = join(self._getTiltSeriesDir(), 'hash.source')
        self.runProgram(MTOOLS, CREATE_POPULATION, [f"--directory {tmpDir}", "--name hash"])
        self.runProgram(MTOOLS, CREATE_SOURCE, ["--name hash", "--dont_version",
                                                f"--population {join(tmpDir, 'hash.population')}",
                                                f"--processing_settings {self._getTiltSeriesSettingsFn()}"])
        newHashes = readSourceHashes(tmpSource)
        cleanPath(tmpDir, tmpSource)
        for sourceFile in glob.glob(join(self._getTiltSeriesDir(), '*.source')):
            hashes = {old: newHashes[name] for name, old in readSourceHashes(sourceFile).items()}
            for fileName in (sourceFile, join(self.getProcessingFolder(), PROCESSING_SPECIES_PARTICLES)):
                with open(fileName, encoding='utf-8-sig') as f:
                    text = f.read()
                for old, new in hashes.items():
                    text = text.replace(old, new)
                with open(fileName, 'w', encoding='utf-8') as f:
                    f.write(text)

    def removeSpeciesStep(self):
        """Remove the previous run's population, species and source from this run's copy, to
        create new ones with the particles introduced. The tilt-series XMLs are kept: they
        hold what M refined about the tilt-series."""
        logger.info(cyanStr(">>> Removing the previous species (the tilt-series are kept)..."))
        cleanPath(self._getPopulationPath(), join(self._getTiltSeriesDir(), 'versions'),
                  *glob.glob(join(self._getTiltSeriesDir(), '*.source')))

    def estimateWeightsStep(self):
        """Estimate B-factor weights from the previous run's per-series FSCs (copied by
        prepareMDataStep) and write them into this run's tilt-series XMLs, as in Warp's
        tutorial (EstimateWeights, then MCore). It has to run before refinementStep:
        MCore deletes refinement_temp/<source>/ when it starts."""
        mode = self.estimateWeights.get()
        logger.info(cyanStr(f">>> Estimating weights: {WEIGHTS_CHOICES[mode]}..."))
        nFsc = len(glob.glob(join(self._getWeightsFscDir(), '*_fsc.mrc')))
        if not nFsc:
            raise Exception("The previous M run left no per-series FSC files "
                            f"({M_REFINEMENT_TEMP}/{M_SOURCE_NAME}/*_fsc.mrc): it did not finish "
                            "a refinement, or it was run with a plugin version that deleted them. "
                            "Run the continuation without estimating weights.")
        logger.info(cyanStr(f">>> Per-series FSCs found for {nFsc} tilt-series"))
        args = [
            f"--population {self._getProcessingPopulation()}",
            f"--source {M_SOURCE_NAME}",
            WEIGHTS_ARGS[mode],
            f"--min_resolution {self.weightsMinResolution.get():g}",
        ]
        self.runProgram(ESTIMATE_WEIGHTS, None, args, useGpu=True)

    def resampleTrajectoriesStep(self):
        """Change the temporal samples of the particle pose trajectories of this run's
        copy of the species (MTools resample_trajectories), as in the last step of Warp's
        tutorial. MCore then refines the resampled trajectories."""
        speciesFile = self._getProcessingSpeciesFile()
        current = readWarpSpeciesTemporalSamples(speciesFile)
        samples = self.resampleTemporalSamples.get()
        if samples == current:
            logger.info(cyanStr(f">>> The species already has {samples} temporal samples: "
                                f"nothing to resample"))
            return
        logger.info(cyanStr(f">>> Resampling the particle trajectories: {current} -> {samples} "
                            f"temporal samples..."))
        args = [
            f"--population {self._getProcessingPopulation()}",
            f"--species {speciesFile}",
            f"--samples {samples}",
        ]
        self.runProgram(MTOOLS, RESAMPLE_TRAJECTORIES, args)
        newSamples = readWarpSpeciesTemporalSamples(speciesFile)
        if newSamples != samples:
            # Older MTools versions report errors on stderr but exit with 0
            raise Exception(f'MTools resample_trajectories did not resample the species: it has '
                            f'{newSamples} temporal samples, {samples} were requested.')

    def refinementStep(self):
        """Run MCore. MCore saves the refined tilt-series (XMLs and source) before it
        reconstructs and saves the species: a refinement that fails in between leaves
        the series of the new round with the species of the previous one. So that a
        Continue of this step refines the same project as the first attempt, the files
        MCore rewrites are backed up before the first attempt and restored before any
        later one. The species maps are not backed up (they are large): MCore writes
        them together with the species file, at the very end."""
        backupDir = self._getPreRefinementDir()
        if exists(backupDir):
            logger.info(cyanStr(">>> Restoring the project as it was before the previous "
                                "refinement attempt..."))
            for name, folder in self._getPreRefinementFiles():
                copyFile(join(backupDir, name), join(folder, name))
        else:
            makePath(backupDir)
            for name, folder in self._getPreRefinementFiles():
                copyFile(join(folder, name), join(backupDir, name))
        logger.info(cyanStr(">>> Running refinement with M..."))
        self.refinement(self._getPopulationPath())
        if self._isNullRefinement():
            # Seen in Warp 2.0.0dev41 with a box of 330 px at 4.6486 Å, but not at 4.66 Å
            logger.warning(yellowStr(
                "MCore did not refine anything: the score of all the tilt-series is 0. It happens "
                "with some values of the species resolution, which sets the box size used in the "
                f"refinement. Repeating it with a resolution {100 * (NULL_REFINEMENT_FACTOR - 1):.1f}% "
                "worse..."))
            for name, folder in self._getPreRefinementFiles():
                copyFile(join(backupDir, name), join(folder, name))
            scaleWarpSpeciesResolution(self._getProcessingSpeciesFile(), NULL_REFINEMENT_FACTOR)
            self.refinement(self._getPopulationPath())
            if self._isNullRefinement():
                raise Exception("MCore did not refine anything: the score of all the tilt-series is 0, "
                                "also after changing the species resolution slightly.")

    def _isNullRefinement(self) -> bool:
        """True if the optimization score of all the series is 0 (or NaN): MCore finishes without
        errors, but it leaves the tilt-series and the particles as they were. Read from the logs
        of its workers, which exist until the run is cleaned or MCore starts again."""
        scores = []
        for logFile in glob.glob(join(self._getPopulationPath(), M_REFINEMENT_TEMP, 'logs', '*-refine-*.log')):
            with open(logFile, errors='ignore') as f:
                scores += [line.split('Final score:')[1].strip() for line in f if 'Final score:' in line]
        nNull = sum(score in ('0', '-0', 'NaN') for score in scores)
        if scores:
            logger.info(cyanStr(f">>> Refinement score: {len(scores) - nNull} of {len(scores)} "
                                f"tilt-series refined"))
        return bool(scores) and nNull == len(scores)

    def createOutputStep(self):
        logger.info(cyanStr(">>> Creating the outputs..."))
        # On a Continue of this step, the CTF series already output are kept
        ctfSet = getattr(self, OUTPUT_CTF_SERIES, None)
        doneTsIds = set(ctfSet.getTSIds()) if ctfSet is not None else set()
        for ts in self._getInTsSet().iterItems(iterate=False):
            if ts.getTsId() not in doneTsIds:
                self.createOutputCTF(ts)
        self.createOutputAverage()
        self.createOutputMask()
        self.createOutputFSC()
        if self.exportRelionParticles.get():
            self.createOutputParticles()
        else:
            logger.info(cyanStr(">>> Particles not exported for RELION (Export the particles for "
                                "RELION? = No)"))

    # --------------------------- UTILS functions -----------------------------
    def _getPopulationPath(self) -> str:
        return self._getExtraPath(M_RESULT_FOLDER)

    def _getProcessingPopulation(self) -> str:
        return join(self._getPopulationPath(), PROCESSING_POPULATION)

    def _getPreRefinementDir(self) -> str:
        return self._getExtraPath(PRE_REFINEMENT_FOLDER)

    def _getPreRefinementFiles(self):
        """(file name, folder) of the files MCore rewrites when it saves a refinement:
        the tilt-series XMLs and the source, the species file and its particles."""
        tsDir = self._getTiltSeriesDir()
        files = [(basename(f), tsDir) for f in sorted(glob.glob(join(tsDir, '*.xml')) +
                                                      glob.glob(join(tsDir, '*.source')))]
        speciesFolder = self.getProcessingFolder()
        if speciesFolder:
            files += [(name, speciesFolder) for name in (PROCESSING_SPECIES_SPECIES,
                                                         PROCESSING_SPECIES_PARTICLES)
                      if exists(join(speciesFolder, name))]
        return files

    def _getWeightsFscDir(self, populationPath: str = None) -> str:
        """Folder where MCore leaves the per-series FSCs EstimateWeights reads."""
        return join(populationPath or self._getPopulationPath(), M_REFINEMENT_TEMP, M_SOURCE_NAME)

    def _getWeightsFscFiles(self, populationPath: str = None) -> list:
        fscDir = self._getWeightsFscDir(populationPath)
        return [f for pattern in M_WEIGHTS_FSC_PATTERNS for f in glob.glob(join(fscDir, pattern))]

    def _getProcessingSpeciesFile(self) -> str:
        """The M species file (.species) of this run's population."""
        folder = self.getProcessingFolder()
        speciesFile = join(folder, PROCESSING_SPECIES_SPECIES) if folder else ''
        if not speciesFile or not exists(speciesFile):
            raise Exception(f'No M species file found ({speciesFile or "no species folder"}).')
        return speciesFile

    def _getFirstMRun(self):
        """First M run of the chain of continuations, or None if a run of the chain is
        missing (e.g. deleted)."""
        prot = self
        while prot is not None and prot.inputFromMProtocol.get():
            prot = prot.inputToMProtocol.get()
        return prot

    def _getExportProt(self):
        """Export particles run of the first M run of the chain (None if missing)."""
        firstRun = self._getFirstMRun()
        return firstRun.exportProt.get() if firstRun is not None else None

    def _getInTsSetPointer(self):
        return self._getExportProt().inTsSet

    def _getInTsSet(self):
        return self._getInTsSetPointer().get()

    def _getExportTsIds(self):
        """Series the export prepared for Warp: those with a .tomostar and an XML (the
        export removes the .tomostar of a series that failed)."""
        exportProt = self._getExportProt()
        tsIds = []
        for tomoStar in sorted(glob.glob(join(exportProt._getTsStarDir(), f'*{TOMOSTAR_EXT}'))):
            tsId = basename(tomoStar)[:-len(TOMOSTAR_EXT)]
            if exists(join(exportProt._getTiltSeriesDir(), f'{tsId}.xml')):
                tsIds.append(tsId)
        return tsIds

    def _getProjectTsIds(self):
        """Series of M's own Warp project (prepareProjectStep): those with a .tomostar
        and an XML. A series whose tilt images could not be written has been removed
        from it (_markFailed)."""
        tsIds = []
        for tomoStar in sorted(glob.glob(join(self._getTsStarDir(), f'*{TOMOSTAR_EXT}'))):
            tsId = basename(tomoStar)[:-len(TOMOSTAR_EXT)]
            if exists(join(self._getTiltSeriesDir(), f'{tsId}.xml')):
                tsIds.append(tsId)
        return tsIds

    def _getWarpTiltImages(self, ts):
        """Tilt images of ts in the series' XML (MoviePath), in the same order: the
        tilts and order Warp indexes the series with. The export wrote the XML, and
        named each tilt image after its index in the tilt-series stack."""
        tsId = ts.getTsId()
        xmlPath = join(self._getTiltSeriesDir(), f'{tsId}.xml')
        names = [basename(path) for path in readWarpTsMoviePaths(xmlPath)]
        if exists(self._getExtraPath(TILT_MOVIES_MAP)):
            with open(self._getExtraPath(TILT_MOVIES_MAP)) as f:
                movies = json.load(f)[tsId]
            names = [movies[name] for name in names]
        tiByName = {getWarpTiltImageName(tsId, ti): ti.clone() for ti in ts.iterItems()}
        missing = [name for name in names if name not in tiByName]
        if missing:
            raise Exception(f'{tsId}: tilt images {missing} of {xmlPath} are not in the input '
                            f'tilt-series of the export run.')
        tiltImages = [tiByName[name] for name in names]
        # The XML stores the negated tilt angles (as the .tomostar)
        xmlAngles = readWarpTsGeometry(xmlPath)['angles']
        for ti, angle in zip(tiltImages, xmlAngles):
            if abs(-ti.getTiltAngle() - angle) > 0.05:
                raise Exception(f'{tsId}: the tilt angle of image {ti.getIndex()} '
                                f'({ti.getTiltAngle()}) does not match {xmlPath} ({-angle}).')
        return tiltImages

    def getInputSetOfReParticles(self):
        """RELION particles the first M run of the chain started from. Their
        coordinates are the ones every run's output particles refer to. The previous
        run's RelionParticles output can't be used: it doesn't exist if that run didn't
        export the particles (exportRelionParticles = No)."""
        prot = self
        while prot.inputFromMProtocol.get() and not prot.replaceSpecies.get():
            prot = prot.inputToMProtocol.get()
        return prot.inReParticles.get()

    def refinement(self, populationPath):
        msg = ">>>Refinement with 2D Image Warp: \n"
        cmd = [
            f"--population {join(populationPath, 'processing.population')}"
        ]

        if self.iter.get() is not None:
            cmd.append(f"--iter {self.iter.get()}")

        if self.refine_imagewarp.get():  # None or empty: don't refine
            msg += "* Refinement Image Warp\n"
            cmd.append(f"--refine_imagewarp {self.refine_imagewarp.get()}")

        if self.refine_volumewarp.get():  # None or empty: don't refine
            msg += "* Refinement Volume Warp\n"
            cmd.append(f"--refine_volumewarp {self.refine_volumewarp.get()}")

        if self.ctf_minresolution.get() is not None:
            cmd.append(f"--ctf_minresolution {self.ctf_minresolution.get():g}")

        if self.refine_particles.get():
            msg += "* Refinement Particles Poses\n"
            cmd.append("--refine_particles")

        if self.inputFromMProtocol.get() and self.refine_tiltmovies.get():
            msg += "* Refine tilt movie alignments\n"
            cmd.append("--refine_tiltmovies")

        if self.refine_mag.get():
            msg += "* Refine anisotropic magnification\n"
            cmd.append("--refine_mag")

        if self.refine_stageangles.get():
            msg += "* Refine stage angles (tilt series only)\n"
            cmd.append("--refine_stageangles")

        if self.ctf_defocus.get():
            msg += "* Refine defocus using a local search\n"
            cmd.append("--ctf_defocus")

        if self.ctf_defocus.get() and self.ctf_defocusexhaustive.get():
            msg += ("* Refine defocus using a more exhaustive grid search in the first "
                    "sub-iteration; only works in combination with ctf_defocus\n")
            cmd.append("--ctf_defocusexhaustive")

        if self.ctf_phase.get():
            msg += "* Refine phase shift (phase plate data only)\n"
            cmd.append("--ctf_phase")

        if self.ctf_cs.get():
            msg += "* Refine spherical aberration, which is also a proxy for pixel size\n"
            cmd.append("--ctf_cs")

        if self.ctf_zernike2.get():
            msg += "* Refine Zernike polynomials of 2nd order (slow)\n"
            cmd.append("--ctf_zernike2")

        if self.ctf_zernike3.get():
            msg += "* Refine Zernike polynomials of 3rd order (beam tilt, trefoil - fast)\n"
            cmd.append("--ctf_zernike3")

        if self.ctf_zernike4.get():
            msg += "* Refine Zernike polynomials of 4th order (slow)\n"
            cmd.append("--ctf_zernike4")

        if self.ctf_zernike5.get():
            msg += "* Refine Zernike polynomials of 5th order (fast)\n"
            cmd.append("--ctf_zernike5")

        logger.info(cyanStr(msg))
        self.runProgram(MCORE, None, cmd, useGpu=True, perDevice=self.numberOfThreads.get())

    @staticmethod
    def _getTemporalMean(rowData, prefix):
        samples = [
            (int(key[len(prefix):]), float(value))
            for key, value in rowData.items()
            if key.startswith(prefix) and key[len(prefix):].isdigit()
        ]

        if not samples:
            raise ValueError(f'No temporal samples found for {prefix}')

        samples.sort(key=lambda item: item[0])
        return sum(value for _, value in samples) / len(samples)

    def createOutputParticles(self):
        processingFolder = self.getProcessingFolder()

        if not processingFolder:
            raise FileNotFoundError(f"No folder found matching the pattern: {MATCHING_PROCESSING_SPECIES_PATTERN}")

        particlesPath = join(processingFolder, PROCESSING_SPECIES_PARTICLES)
        sourceTable = emtools.metadata.StarFile(particlesPath).getTable('')
        outputFolder = self._getExtraPath(MATCHING_FOLDER)
        makePath(outputFolder)

        groupedRows = defaultdict(list)
        for row in sourceTable:
            micrographName = row.wrpSourceName
            groupedRows[micrographName].append(row)

        for micrographName, rows in groupedRows.items():
            cleanName = removeBaseExt(micrographName)
            outputFilePath = join(outputFolder, f"{cleanName}.star")

            columnNames = [
                RLN_COORDINATE_X,
                RLN_COORDINATE_Y,
                RLN_COORDINATE_Z,
                RLN_ANGLE_ROT,
                RLN_ANGLE_TILT,
                RLN_ANGLE_PSI,
                RLN_RAMDOM_SUBSET,
                RLN_MICROGRAPH_NAME,
                RLN_SOURCE_HASH
            ]

            outputTable = emtools.metadata.Table(columns=columnNames)
            outputStar = emtools.metadata.StarFile(outputFilePath, 'w')
            outputStar.writeHeader('', outputTable)
            # Normalized coordinates (--normalized_coords) are fractions of Warp's
            # volume: Tomo/Dimensions* (tilt-series pixels) x the tilt-series pixel size.
            # M's coordinates (wrpCoordinate*) are in Å.
            tsPixelSize = self._getTsPixelSize()

            for row in rows:
                rowData = row._asdict()

                coordX = self._getTemporalMean(rowData, 'wrpCoordinateX')
                coordY = self._getTemporalMean(rowData, 'wrpCoordinateY')
                coordZ = self._getTemporalMean(rowData, 'wrpCoordinateZ')

                angleRot = self._getTemporalMean(rowData, 'wrpAngleRot')
                angleTilt = self._getTemporalMean(rowData, 'wrpAngleTilt')
                anglePsi = self._getTemporalMean(rowData, 'wrpAnglePsi')

                rowValues = [
                    coordX / (tsPixelSize * self.x_dimension.get()),
                    coordY / (tsPixelSize * self.y_dimension.get()),
                    coordZ / (tsPixelSize * self.tomo_thickness.get()),
                    angleRot,
                    angleTilt,
                    anglePsi,
                    rowData['wrpRandomSubset'],
                    rowData['wrpSourceName'],
                    rowData['wrpSourceHash']
                ]

                outputStar._writeRowValues(rowValues)

            outputStar.close()

        self.exportParticles()

        # Output Relion particles
        inReParticles = self.getInputSetOfReParticles()
        coordSet = inReParticles.getCoordinates3D()
        tsSet = self._getInTsSet()
        boxSize = self._getExportBoxSize()
        acq = tsSet.getAcquisition()
        relionFolder = self._getExtraPath(RELION_FOLDER)
        are2dStacks = True

        psubtomoSet = createSetOfRelionPSubtomograms(self._getPath(),
                                                     self.writeOptimisationSetStar(relionFolder),
                                                     coordSet,
                                                     template='pseudosubtomograms%s.sqlite',
                                                     tsSamplingRate=tsSet.getSamplingRate(),
                                                     relionBinning=self._getExportPixelSize() / tsSet.getSamplingRate(),
                                                     boxSize=boxSize,
                                                     are2dStacks=are2dStacks,
                                                     acquisition=acq)

        modifyStarFileMultiTable(join(relionFolder, MATCHING_PARTICLES_STAR),
                                 '_rlnImageName', lambda v: self.normalizeParticlesPath(v))
        modifyStarFileMultiTable(join(relionFolder, MATCHING_TOMOGRAMS_STAR),
                                 '_rlnTomoTiltSeriesName', lambda v: self.normalizeTomogramsPath(v))
        # Fill the set with the generated particles
        readSetOfPseudoSubtomograms(psubtomoSet)
        outDict = {OUTPUT_RELION_PARTICLES: psubtomoSet}
        self._defineOutputs(**outDict)

    def exportParticles(self):
        logger.info(cyanStr(">>> Exporting particles..."))
        settingFile = self._getExtraPath(TILTSERIES_SETTINGS)
        matchingFolder = self._getExtraPath(MATCHING_FOLDER)
        output = self._getExtraPath(RELION_FOLDER)
        makePath(output)
        boxSize = self._getExportBoxSize()
        cmd = [
            f"--settings {abspath(settingFile)}",
            f"--input_directory {matchingFolder}",
            "--input_pattern *.star",
            f"--output_star {join(output, 'matching.star')}",
            f"--output_angpix {self._getExportPixelSize()}",
            f"--box {boxSize}",
            # From the species: in a continuation run the form's diameter is not used
            f"--diameter {readWarpSpeciesDiameter(self._getProcessingSpeciesFile()):g}",
            "--relative_output_paths",
            "--normalized_coords",
            "--2d"
        ]
        self.runProgram(WARP_TOOLS, TS_EXPORT_PARTICLES, cmd, useGpu=True)

    def createOutputAverage(self):
        processingFolder = self.getProcessingFolder()

        if not processingFolder:
            raise FileNotFoundError(f"No folder found matching the pattern: {MATCHING_PROCESSING_SPECIES_PATTERN}")

        # Output volume
        vol = AverageSubTomogram()
        sourceVolName = join(processingFolder, PROCESSING_SPECIES_AVERAGE)
        sourceHalf1 = join(processingFolder, PROCESSING_SPECIES_HALF1)
        sourceHalf2 = join(processingFolder, PROCESSING_SPECIES_HALF2)
        volName = self._getPath(PROCESSING_SPECIES_AVERAGE)
        half1 = self._getPath(PROCESSING_SPECIES_HALF1)
        half2 = self._getPath(PROCESSING_SPECIES_HALF2)

        copyFile(sourceVolName, volName)
        copyFile(sourceHalf1, half1)
        copyFile(sourceHalf2, half2)

        fixVolume(volName)  # Fix header for xmipp to consider it a volume instead of a stack
        fixVolume(half1)
        fixVolume(half2)
        vol.setFileName(volName)
        sr = self._getSpeciesPixelSize()
        vol.setSamplingRate(sr)
        vol.setHalfMaps([half1, half2])
        self._defineOutputs(**{OUPUT_AVERAGE_SUBTOMOGRAM: vol})
        self.globalResolution.set(self._readSpeciesResolution())

    def createOutputFSC(self):
        """Output M's FSC curves between the half-maps of the final species
        (<species>_fsc.star), as a SetOfFSCs, like the RELION refine protocol does with
        rlnGoldStandardFsc. One FSC per curve, labelled after M's column:
        - FSCCorrected: the masked FSC corrected by high-resolution noise
          substitution (FSC.GetCorrectedFSC); M takes the global resolution from it
          (FSC = 0.143);
        - FSCMasked, FSCUnmasked: with and without the soft mask;
        - FSCRandomized: masked FSC of the half-maps with their phases randomized
          beyond the frequency where the unmasked FSC drops below 0.8, i.e. the
          correlation the mask itself adds."""
        fscFile = join(self.getProcessingFolder(), PROCESSING_SPECIES_FSC)
        if not exists(fscFile):
            logger.warning(yellowStr(f'No FSC file found ({fscFile}): no FSC output.'))
            return
        frequencies, curves = readWarpSpeciesFsc(fscFile)
        fscSet = self._createSetOfFSCs()
        for column in M_FSC_COLUMNS:
            fsc = FSC(objLabel=column[3:])  # Without the 'wrp' prefix
            fsc.setData(frequencies, curves[column])
            fscSet.append(fsc)
        fscSet.write()
        self._defineOutputs(**{OUTPUT_FSCS: fscSet})

    def createOutputMask(self):
        processingFolder = self.getProcessingFolder()
        if not processingFolder:
            raise FileNotFoundError(f"No folder found matching the pattern: {MATCHING_PROCESSING_SPECIES_PATTERN}")

        volMask = VolumeMask()
        sourceMaskFilePath = join(processingFolder, PROCESSING_SPECIES_MASK)
        maskFilePath = self._getPath(PROCESSING_SPECIES_MASK)
        copyFile(sourceMaskFilePath, maskFilePath)
        fixVolume(maskFilePath)
        volMask.setFileName(maskFilePath)
        sr = self._getSpeciesPixelSize()
        volMask.setSamplingRate(sr)
        self._defineOutputs(**{OUTPUT_MASK_SUBTOMOGRAM: volMask})

    def _getSpeciesPixelSize(self) -> float:
        """Pixel size of the species maps (create_species --angpix_resample if given,
        else the reference's), which the output maps and particles are written at."""
        return readWarpSpeciesPixelSize(self._getProcessingSpeciesFile())

    def _getExportPixelSize(self) -> float:
        """Pixel size of the particles exported for RELION."""
        return self._getSpeciesPixelSize() * self.exportBinning.get()

    def _getExportBoxSize(self) -> int:
        """Box size (even) of the particles exported for RELION."""
        return 2 * round(self.AverageSubTomogram.getDim()[0] / self.exportBinning.get() / 2)

    def _getTsPixelSize(self) -> float:
        """Tilt-series pixel size of the Warp settings: the unit of Tomo/Dimensions*."""
        return readWarpSettingsPixelSize(self._getTiltSeriesSettingsFn())

    def _readSpeciesResolution(self) -> float:
        """Global resolution (Å) stored in the species file."""
        speciesFile = self._getProcessingSpeciesFile()
        resolution = extractGlobalResolution(speciesFile)
        if not resolution:
            raise Exception(f'Unable to read the global resolution of the species ({speciesFile}).')
        return float(resolution)

    def getProcessingFolder(self) -> str:
        """Folder of the species (m/species/processing_species_<id>), or '' if there is
        none yet. The population has a single species; createSpeciesStep removes the
        folders of failed attempts."""
        folders = sorted(glob.glob(join(self._getPopulationPath(), SPECIES_FOLDER,
                                        MATCHING_PROCESSING_SPECIES_PATTERN)))
        return folders[0] if folders else ''

    def createOutputCTF(self, ts):
        tsId = ts.getTsId()
        processingFolder = abspath(self._getExtraPath(TILTSERIES_FOLDER))
        defocusFilePath = join(processingFolder, tsId + '.xml')

        if ts.isEnabled() and exists(defocusFilePath):
            outputSetOfCTFTomoSeries = self.getOutputSetOfCTFTomoSeries(OUTPUT_CTF_SERIES)

            newCTFTomoSeries = CTFTomoSeries(tsId=tsId)
            newCTFTomoSeries.copyInfo(ts)
            newCTFTomoSeries.setTiltSeries(ts)
            outputSetOfCTFTomoSeries.append(newCTFTomoSeries)

            ctfData, gridCtfData = parseCtfXMLFile(defocusFilePath)

            defaultDefocusDelta = float(ctfData['DefocusDelta']) * 1e4
            defaultDefocusAngle = float(ctfData['DefocusAngle'])

            # Grid nodes are indexed like the tilts of the XML
            tiltImages = self._getWarpTiltImages(ts)

            for index, ti in enumerate(tiltImages):
                if index not in gridCtfData["Nodes"]:
                    raise ValueError(
                        f'No Warp CTF defocus found for tilt index {index} '
                        f'in tilt-series {tsId}'
                    )

                defocus = gridCtfData["Nodes"][index]
                defocusDelta = gridCtfData["DeltaNodes"].get(
                    index, defaultDefocusDelta
                )
                defocusAngle = gridCtfData["AngleNodes"].get(
                    index, defaultDefocusAngle
                )

                defocusU = defocus + defocusDelta
                defocusV = defocus - defocusDelta

                itemIndex = index + 1

                newCTFTomo = CTFTomo()
                newCTFTomo.setAcquisitionOrder(ti.getAcquisitionOrder())
                newCTFTomo.setIndex(itemIndex)
                newCTFTomo.setDefocusU(defocusU)
                newCTFTomo.setDefocusV(defocusV)
                newCTFTomo.setDefocusAngle(defocusAngle)
                newCTFTomo.setResolution(0)
                newCTFTomo.setFitQuality(0)
                newCTFTomo.standardize()

                newCTFTomoSeries.append(newCTFTomo)

            outputSetOfCTFTomoSeries.update(newCTFTomoSeries)
            outputSetOfCTFTomoSeries.write()
            self._store(outputSetOfCTFTomoSeries)

    def getOutputSetOfCTFTomoSeries(self, outputSetName):
        outputSetOfCTFTomoSeries = getattr(self, outputSetName, None)

        if outputSetOfCTFTomoSeries:
            outputSetOfCTFTomoSeries.enableAppend()
        else:
            outputSetOfCTFTomoSeries = SetOfCTFTomoSeries.create(self._getPath(),
                                                                 template='CTFmodels%s.sqlite')
            tsSet = self._getInTsSetPointer()
            outputSetOfCTFTomoSeries.setSetOfTiltSeries(tsSet)
            outputSetOfCTFTomoSeries.setStreamState(Set.STREAM_OPEN)
            self._defineOutputs(**{outputSetName: outputSetOfCTFTomoSeries})
            self._defineCtfRelation(outputSetOfCTFTomoSeries, tsSet)

        return outputSetOfCTFTomoSeries

    def closeOutputStep(self):
        """Finalizes and closes the output sets. """
        self._closeOutputSet()

    def allowsDelete(self, obj):
        return True

    def _cleanExtraFiles(self):
        """Called by Scipion when the run finishes successfully. Deletes what nothing
        reads afterwards:
        - the species and source versions/: full copies per version, which Warp writes
          (Species.Commit, DataSource.Commit) but never reads back;
        - m/refinement_temp/: MCore's working folder (it deletes and recreates its
          staging and logs at each start), except the per-series FSCs in
          refinement_temp/<source>/ (about 1.5 MB per series), which EstimateWeights
          reads in a continuation run;
        - warp_tiltseries/tasks/: the work queue of ts_export_particles;
        - pre_refinement/: the backup refinementStep restores on a Continue.
        Kept: the population, source, XMLs, species files and tilt images (needed to
        continue in M), and the exported particles (the RelionParticles output)."""
        refinementTemp = join(self._getPopulationPath(), M_REFINEMENT_TEMP)
        fscDir = self._getWeightsFscDir()
        keep = set(self._getWeightsFscFiles())
        toClean = [path for path in glob.glob(join(refinementTemp, '*')) if path != fscDir]
        toClean += [path for path in glob.glob(join(fscDir, '*')) if path not in keep]
        toClean += [join(self._getTiltSeriesDir(), 'tasks'),
                    join(self._getTiltSeriesDir(), 'versions'),
                    self._getPreRefinementDir()]
        speciesFolder = self.getProcessingFolder()
        if speciesFolder:
            toClean.append(join(speciesFolder, 'versions'))
        logger.info(cyanStr(f">>> Removing files not needed after the run ({len(keep)} per-series "
                            f"FSC files kept for EstimateWeights): " +
                            ", ".join(path for path in toClean if exists(path))))
        cleanPath(*toClean)

    def _markFailed(self, tsId: str, msg: str):
        """Drop a tilt-series from M's Warp project. create_source loads every
        .tomostar with an XML, so the series is removed from disk, together with any
        tilt image already written. That also keeps the failure across a resumed run
        (_getProjectTsIds)."""
        logger.error(redStr(f'tsId = {tsId} -> {msg}. Skipping... '))
        logger.error(traceback.format_exc())
        self.failedTsIds.append(tsId)
        cleanPath(join(self._getTsStarDir(), f'{tsId}{TOMOSTAR_EXT}'),
                  join(self._getTiltSeriesDir(), f'{tsId}.xml'),
                  *glob.glob(join(self._getAveragesDir(), f'{tsId}_*.mrc')),
                  *glob.glob(join(self._getTiltImagesDir(), f'{tsId}_*.mrc')))

    # --------------------------- INFO functions ------------------------------
    def _validate(self):
        errors = []
        if self.exportRelionParticles.get() and not self.exportBinning.get() >= 1:
            errors.append('Binning of the exported particles: it must be 1 or more.')
        if self.inputFromMProtocol.get():
            errors += self._validatePreviousMRun()
            prevProt = self.inputToMProtocol.get()
            if self.refine_tiltmovies.get() and self.tiltMoviesProt.get() is None and prevProt is not None \
                    and not exists(prevProt._getExtraPath(TILT_MOVIES_MAP)):
                errors.append('Refine tilt movie alignments: the Warp motion correction run is required.')
            if self.replaceSpecies.get():
                if self.diameter.get() is None or self.diameter.get() <= 0:
                    errors.append('Molecule diameter (Å): a positive diameter is required.')
                if self.estimateWeights.get() != WEIGHTS_NO or self.resampleTemporalSamples.get():
                    errors.append('The weights estimation and the resampling of the temporal samples '
                                  'use the previous species, so they are not compatible with '
                                  'replacing the particles: do them in a later run.')
                errors += self._validateMask()
            return errors
        diameter = self.diameter.get()
        if diameter is None or diameter <= 0:
            errors.append('Molecule diameter (Å): a positive diameter is required.')
        errors += self._validateMask()
        exportProt = self.exportProt.get()
        if exportProt is None:
            return errors  # Already reported by Scipion's input validation
        if not exists(exportProt._getTiltSeriesSettingsFn()):
            errors.append('The Warp export particles run has no Warp settings file.')
        elif not self._getExportTsIds():
            errors.append('The Warp export particles run has no tilt-series prepared for Warp.')
        return errors

    def _validateMask(self):
        """create_species takes a single pixel size (--angpix, the reference's) for the
        half-maps and the mask, and needs them on the same grid."""
        reference = self.averageSubtomogram.get()
        mask = self.refMask.get()
        if reference is None or mask is None:
            return []  # Already reported by Scipion's input validation
        errors = []
        refSr, maskSr = reference.getSamplingRate(), mask.getSamplingRate()
        if abs(refSr - maskSr) > 0.01 * refSr:
            errors.append(f'The mask pixel size ({maskSr:.3f} Å) differs from the reference '
                          f'volume one ({refSr:.3f} Å). M reads both at the reference pixel size: '
                          f'resample the mask to it.')
        refDims, maskDims = reference.getDim(), mask.getDim()
        if refDims != maskDims:
            errors.append(f'The mask dimensions {maskDims} differ from the reference volume '
                          f'ones {refDims}: M needs both on the same grid.')
        return errors

    def _validatePreviousMRun(self):
        """A continuation run copies the previous run's Warp project (prepareMDataStep)
        and reads the volume size from the export run of the chain (_insertAllSteps):
        check that both are there and consistent. The previous run must not be running
        (its project would be copied while MCore rewrites it), and must have finished
        its refinement: MCore saves the refined tilt-series before the species, so a
        run that failed inside MCore has the series of the new round with the species
        of the previous one. Having the output map (created right after the refinement)
        is the sign of a finished refinement; a run that failed later (e.g. in the RELION
        export) has a usable project."""
        errors = []
        samples = self.resampleTemporalSamples.get()
        if samples is not None and samples < 1:
            errors.append('Resample temporal samples: the number of samples must be at least 1.')
        prevProt = self.inputToMProtocol.get()
        if prevProt is None:
            return errors  # Already reported by Scipion's input validation
        prevName = prevProt.getRunName()
        if prevProt.isActive():
            errors.append(f'The previous M run ({prevName}) is still running: wait until it '
                          f'finishes.')
            return errors
        if not exists(prevProt._getProcessingPopulation()):
            errors.append(f'The previous M run ({prevName}) has no M population '
                          f'({PROCESSING_POPULATION}): it did not get to create it.')
        elif not prevProt.getProcessingFolder() or \
                not exists(join(prevProt.getProcessingFolder(), PROCESSING_SPECIES_SPECIES)):
            errors.append(f'The previous M run ({prevName}) has no M species: it did not get '
                          f'to create it.')
        elif getattr(prevProt, OUPUT_AVERAGE_SUBTOMOGRAM, None) is None:
            errors.append(f'The previous M run ({prevName}) did not finish its refinement (it has '
                          f'no output map). If MCore failed, its project mixes the tilt-series of '
                          f'the new round with the species of the previous one: continue that run '
                          f'(it restores its project before refining again) or continue from an '
                          f'earlier run.')
        if self.estimateWeights.get() != WEIGHTS_NO and \
                not glob.glob(join(self._getWeightsFscDir(prevProt._getPopulationPath()), '*_fsc.mrc')):
            errors.append(f'Estimate weights: the previous M run ({prevName}) has no per-series '
                          f'FSC files ({M_REFINEMENT_TEMP}/{M_SOURCE_NAME}/*_fsc.mrc). They are '
                          'written by a refinement and kept after the run since this plugin '
                          'version; runs cleaned by an earlier version no longer have them.')
        if self._getFirstMRun() is None:
            errors.append('A run of the chain of M runs this one continues from is missing.')
            return errors
        exportProt = self._getExportProt()
        if exportProt is None or not exists(exportProt._getTiltSeriesSettingsFn()):
            errors.append('The Warp export particles run of the first M run of the chain is '
                          'missing or has no Warp settings file.')
        return errors

    def _summary(self):
        summary = []
        if self.inputResolution.get() is not None:
            summary.append(f"* Input half-maps resolution: {self.inputResolution.get():.2f} Å")
        if self.setupResolution.get() is not None:
            summary.append(f"* Resolution with the imported geometry (before refining): "
                           f"{self.setupResolution.get():.2f} Å")
            if (self.inputResolution.get() is not None and
                    self.setupResolution.get() > SETUP_RESOLUTION_TOLERANCE * self.inputResolution.get()):
                summary.append(f"* *Warning*: more than {SETUP_RESOLUTION_TOLERANCE}x worse than the "
                               f"input half-maps; the refinement went on as requested.")
        if self.inputFromMProtocol.get() and self.estimateWeights.get() != WEIGHTS_NO:
            summary.append(f"* Weights estimated before refining: "
                           f"{WEIGHTS_CHOICES[self.estimateWeights.get()].lower()}")
        if self.inputFromMProtocol.get() and self.resampleTemporalSamples.get():
            summary.append(f"* Particle trajectories resampled to "
                           f"{self.resampleTemporalSamples.get()} temporal samples")
        if self.globalResolution.get() is not None:
            summary.append(f"* Global resolution: {self.globalResolution.get():.2f} Å")
        return summary

    def _methods(self):
        methods = []
        if self.globalResolution.get() is None:
            return methods
        if self.inputFromMProtocol.get():
            methods.append(f"The particles were further refined in M [Tegunov2021], continuing "
                           f"from the previous M run {self.inputToMProtocol.get().getRunName()}.")
        else:
            methods.append("The particles were refined in M [Tegunov2021] (multi-particle "
                           "refinement of the tilt-series geometry, the CTF and the particle "
                           "poses).")
        methods.append(f"The final map has a global resolution of "
                       f"{self.globalResolution.get():.2f} Å (FSC = 0.143).")
        return methods
