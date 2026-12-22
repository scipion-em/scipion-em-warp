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
import os
from collections import defaultdict

import emtools.metadata

from pwem.convert.headers import fixVolume
from pwem.objects import VolumeMask
from pyworkflow import BETA
import pyworkflow.protocol.params as params
import pyworkflow.utils as pwutils
from pyworkflow.object import Integer, Set, Float
from pyworkflow.protocol import GPU_LIST

from reliontomo.convert import convert50_tomo, readSetOfPseudoSubtomograms
from reliontomo.objects import createSetOfRelionPSubtomograms
from tomo.objects import CTFTomoSeries, CTFTomo, SetOfCTFTomoSeries,  AverageSubTomogram

from warp.constants import *
from warp.protocols.protocol_base import ProtWarpBase
from warp.utils import updateCtFXMLFile, parseCtfXMLFile, extractGlobalResolution, modifyStarFileMultiTable


class ProtWarpMHigResolutionRefinement(ProtWarpBase):
    """
    High Resolution Refinements in M
    More info:
        https://warpem.github.io/warp/user_guide/warptools/quick_start_warptools_tilt_series/#initial-3d-refinement-in-relion
    """

    _label = 'M high resolution refinement'
    _devStatus = BETA

    def __init__(self, **kwargs):
        ProtWarpBase.__init__(self, **kwargs)

    # --------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        form.addSection("Input")
        form.addParam("inputFromMProtocol", params.BooleanParam, default=False,
                      label="Input from M protocol ?",
                      help='Select a M high resolution refinement protocol or an input data')
        form.addParam("inputToMProtocol", params.PointerParam, default=None,
                      pointerClass="ProtWarpMHigResolutionRefinement",
                      label="M protocol",
                      help='M high resolution refinement protocol',
                      condition='inputFromMProtocol')
        form.addParam('inputSet',
                      params.PointerParam,
                      pointerClass='SetOfTiltSeries',
                      label='Input set of tilt-series',
                      help='Input set of tilt-series')
        form.addParam('inputSetOfCtfTomoSeries',
                      params.PointerParam,
                      condition='not inputFromMProtocol',
                      label="Input CTF estimation",
                      pointerClass='SetOfCTFTomoSeries',
                      help='Select the CTF estimation for the set '
                           'of tilt-series.')
        form.addParam('inReParticles', params.PointerParam,
                      condition='not inputFromMProtocol',
                      pointerClass='RelionSetOfPseudoSubtomograms',
                      label='Relion pseudosubtomograms',
                      help='Relion set of pseudoSubtomograms')
        form.addParam('averageSubtomogram', params.PointerParam, pointerClass='Volume',
                      pointerCondition='hasHalfMaps',
                      condition='not inputFromMProtocol',
                      default=None,
                      label='Reference volume',
                      help='Average subtomogram with half maps')
        form.addParam('refMask', params.PointerParam, pointerClass='VolumeMask, Volume',
                      condition='not inputFromMProtocol',
                      default=None,
                      label='Mask',
                      help='Path to a tight binary mask file. M will automatically expand and smooth it based on '
                           'current resolution')

        form.addSection("Species")
        form.addParam('diameter', params.IntParam, default=None,
                      important=True,
                      label='Molecule diameter (Å)',
                      help=' Molecule diameter in Angstrom.')
        form.addParam('symmetry', params.StringParam, default='C1',
                      label='Symmetry',
                      help='Default: C1. Symmetry of the template, e.g. C1, D7, O')
        form.addParam('temporal_samples', params.IntParam, default=1,
                      label='Temporal samples',
                      help="Number of temporal samples in each particle pose's trajectory.")
        form.addParam('angpix_resample', params.FloatParam, default=None,
                      allowsNull=True,
                      label='Angpix resample',
                      help="Resample half-maps and masks to this pixel size.")
        form.addParam('lowpass', params.FloatParam, default=None,
                      label='Gaussian low-pass filter',
                      help="Optional low-pass filter (in Å), applied to both half-maps")

        form.addSection("Refinement")
        form.addParam('iter', params.IntParam, default=None,
                      allowsNull=True,
                      label='Refinement sub-iterations',
                      help='Number of refinement sub-iterations')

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

        form.addParam('refine_stageangles', params.BooleanParam, default=True,
                      label='Refine stage angles',
                      help="Refine stage angles (tilt series only)")

        form.addParam('refine_mag', params.BooleanParam, default=False,
                      label='Refine anisotropic magnification',
                      help="Refine anisotropic magnification")

        form.addParam('ctf_defocus', params.BooleanParam, default=True,
                      label='Refine defocus',
                      help="Refine defocus using a local search")

        form.addParam('ctf_defocusexhaustive', params.BooleanParam, default=True,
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

        form.addParam('ctf_phase', params.BooleanParam, default=False,
                      label='Refine phase shift',
                      help="Refine phase shift (phase plate data only)")

        form.addParam('ctf_cs', params.BooleanParam, default=False,
                      label='Refine spherical aberration',
                      help="Refine spherical aberration, which is also a proxy for pixel size")

        form.addParam('ctf_zernike2', params.BooleanParam, default=False,
                      label='Refine Zernike polynomials of 2nd order',
                      help="Refine Zernike polynomials of 2nd order (slow)")

        form.addParam('ctf_zernike3', params.BooleanParam, default=False,
                      label='Refine Zernike polynomials of 3rd order',
                      help="Refine Zernike polynomials of 3rd order (beam tilt, trefoil – fast)")

        form.addParam('ctf_zernike4', params.BooleanParam, default=False,
                      label='Refine Zernike polynomials of 4th order',
                      help="Refine Zernike polynomials of 4th order (slow)")

        form.addParam('ctf_zernike5', params.BooleanParam, default=False,
                      label='Refine Zernike polynomials of 5th order',
                      help="Refine Zernike polynomials of 5th order (fast)")

        form.addHidden(GPU_LIST, params.StringParam, default='0',
                       label='Choose GPU IDs:', validators=[params.NonEmpty],
                       help='Space-separated list of GPU IDs to use for processing. '
                            'Default: all GPUs in the system For example: "0 1 5"')

    def _insertAllSteps(self):
        self.globalResolution = Float()
        inReParticles = self.getInputSetOfReParticles()
        inputTs = self.getInputSetTS()
        coordSet = inReParticles.getCoordinates3D()
        tsSr = inputTs.getSamplingRate()
        coordSr = coordSet.getSamplingRate()
        tomoDim = coordSet.getPrecedents().getDim()
        scaleFactor = coordSr / tsSr
        self.tomo_thickness = Integer(round(tomoDim[2] * scaleFactor))
        self.x_dimension = Integer(round(tomoDim[0] * scaleFactor))
        self.y_dimension = Integer(round(tomoDim[1] * scaleFactor))

        if not self.inputFromMProtocol.get():
            self._insertFunctionStep(self.prepareDataStep, needsGPU=True)
            self._insertFunctionStep(self.createPopulationStep, needsGPU=False)
            self._insertFunctionStep(self.createSourcesStep, needsGPU=False)
            self._insertFunctionStep(self.createSpeciesStep, needsGPU=True)
            self._insertFunctionStep(self.checkSetup, needsGPU=True)
        else:
            self._insertFunctionStep(self.prepareMDataStep, needsGPU=False)
        self._insertFunctionStep(self.refinementStep, needsGPU=True)
        self._insertFunctionStep(self.createOutputStep, needsGPU=False)
        self._insertFunctionStep(self.closeOutputStep, needsGPU=False)

    def getInputSetTS(self):
        inputSet = self.inputSet.get()
        if self.inputFromMProtocol.get():
            mPrevProt = self.inputToMProtocol.get()
            while mPrevProt.inputFromMProtocol != None:
                mPrevProt = mPrevProt.inputFromMProtocol
            inputSet = mPrevProt.inputSet.get()
        return inputSet

    def getInputSetOfCtfTomoSeries(self):
        inputSetOfCtfTomoSeries = self.inputSetOfCtfTomoSeries.get()
        if self.inputFromMProtocol.get():
            mPrevProt = self.inputToMProtocol.get()
            inputSetOfCtfTomoSeries = mPrevProt.CTFTomoSeries
        return inputSetOfCtfTomoSeries

    def getInputSetOfReParticles(self):
        inReParticles = self.inReParticles.get()
        if self.inputFromMProtocol.get():
            mPrevProt = self.inputToMProtocol.get()
            inReParticles = mPrevProt.RelionParticles
        return inReParticles

    def getInputAverageSubtomogram(self):
        averageSubtomogram = self.averageSubtomogram.get()
        if self.inputFromMProtocol.get():
            mPrevProt = self.inputToMProtocol.get()
            averageSubtomogram = mPrevProt.AverageSubTomogram
        return averageSubtomogram

    def getRefMask(self):
        refMask = self.refMask.get()
        if self.inputFromMProtocol.get():
            mPrevProt = self.inputToMProtocol.get()
            refMask = mPrevProt.MaskSubTomogram
        return refMask

    def prepareMDataStep(self):
        mPrevProt = self.inputToMProtocol.get()
        mPrevProtExtraPath = mPrevProt._getExtraPath()
        pwutils.cleanPath(self._getExtraPath())
        pwutils.createLink(mPrevProtExtraPath, self.getPath('extra'))

    def prepareDataStep(self):
        inReParticles = self.getInputSetOfReParticles()
        outPath = self._getExtraPath()
        writer = convert50_tomo.Writer()
        writer.pseudoSubtomograms2Star(inReParticles, outPath, isWarp=True)

        inputTs = self.getInputSetTS()
        tsSr = inputTs.getSamplingRate()

        self.createTiltSeriesSetting(None)
        for ts in inputTs.iterItems(iterate=False):
            self.tsDataPrepare(ts)
            self.createImodFiles(ts)
        self.tsCtfEstimation(tsSr)
        self.updateCTFValues()
        self.tsImportAligments()

    def createPopulationStep(self):
        self.info(">>> Creating population...")
        tsResults = os.path.join(self._getExtraPath(), 'm')
        argsDict = {
            "--directory": tsResults,
            "--name": 'processing'
        }
        self.runProgram(argsDict, MTOOLS, CREATE_POPULATION)

    def createSourcesStep(self):
        self.info(">>> Creating sources...")
        populationPath = os.path.join(self._getExtraPath('m'))
        settingFile = self._getExtraPath(TILTSERIE_SETTINGS)
        argsDict = {
            "--name": 'processing',
            "--population": os.path.join(populationPath, 'processing.population'),
            "--processing_settings": os.path.abspath(settingFile)
        }
        self.runProgram(argsDict, MTOOLS, CREATE_SOURCES)

    def createSpeciesStep(self):
        extraPath = self._getExtraPath()
        averageSubTomoHalfMaps = self.averageSubtomogram.get().getHalfMaps(asList=True)
        populationPath = os.path.join(self._getExtraPath(M_RESULT_FOLDER))
        mask = self.refMask.get().getFileName()
        voxelSize = self.averageSubtomogram.get().getSamplingRate()

        argsDict = {
            "--population": os.path.join(populationPath, 'processing.population'),
            "--name": 'processing_species',
            "--diameter": self.diameter.get(),
            "--sym": self.symmetry.get(),
            "--temporal_samples": self.temporal_samples.get(),
            "--half1": averageSubTomoHalfMaps[0],
            "--half2": averageSubTomoHalfMaps[1],
            "--mask": mask,
            "--particles_relion": os.path.join(extraPath, 'inParticles.star'),
            "--lowpass": self.lowpass.get(),
            "--angpix": voxelSize

        }
        if self.angpix_resample.get() is not None:
            argsDict["--angpix_resample"] = self.angpix_resample.get()

        self.runProgram(argsDict, MTOOLS, CREATE_SPECIES)

    def refinementStep(self):
        populationPath = os.path.join(self._getExtraPath('m'))
        self.info(">>> Running M to check setup...")
        self.refinement(populationPath)

    def checkSetup(self):
        populationPath = os.path.join(self._getExtraPath('m'))
        argsDict = {
            "--population": os.path.join(populationPath, 'processing.population'),
            "--iter": 0
        }
        self.runProgram(argsDict, MCORE, None)

    def refinement(self, populationPath):
        msg = ">>>Refinement with 2D Image Warp: \n"
        argsDict = {
            "--population": os.path.join(populationPath, 'processing.population'),
        }

        cmd = ''

        if self.iter.get() is not None:
            argsDict["--iter"] = self.iter.get()

        if self.refine_imagewarp.get() is not None:
            msg += "* Refinement Image Warp \n"
            argsDict["--refine_imagewarp"] = self.refine_imagewarp.get()

        if self.refine_volumewarp.get():  # None or empty: don't refine
            msg += "* Refinement Volume Warp \n"
            argsDict["--refine_volumewarp"] = self.refine_volumewarp.get()

        if self.ctf_minresolution.get() is not None:
            argsDict["--ctf_minresolution"] = self.ctf_minresolution.get()

        if self.refine_particles.get():
            msg += "* Refinement Particles Poses \n"
            cmd += '--refine_particles '

        if self.refine_mag.get():
            msg += "* Refine anisotropic magnification \n"
            cmd += '--refine_mag '

        if self.refine_stageangles.get():
            msg += "* Refine stage angles (tilt series only) \n"
            cmd += '--refine_stageangles '

        if self.ctf_defocus.get():
            msg += "* Refine defocus using a local search \n"
            cmd += '--ctf_defocus '

        if self.ctf_defocusexhaustive.get():
            msg += ("* Refine defocus using a more exhaustive grid search in the first sub-iteration; "
                    "only works in combination with ctf_defocus \n")
            cmd += '--ctf_defocusexhaustive '

        if self.ctf_phase.get():
            msg += "* Refine phase shift (phase plate data only) \n"
            cmd += '--ctf_phase '

        if self.ctf_cs.get():
            msg += "* Refine spherical aberration, which is also a proxy for pixel size \n"
            cmd += '--ctf_cs '

        if self.ctf_zernike2.get():
            msg += "* Refine Zernike polynomials of 2nd order (slow) \n"
            cmd += '--ctf_zernike2 '

        if self.ctf_zernike3.get():
            msg += "* Refine Zernike polynomials of 3rd order (beam tilt, trefoil – fast) \n"
            cmd += '--ctf_zernike3 '

        if self.ctf_zernike4.get():
            msg += "* Refine Zernike polynomials of 4th order (slow) \n"
            cmd += '--ctf_zernike4 '

        if self.ctf_zernike5.get():
            msg += "* Refine Zernike polynomials of 5th order (fast) \n"
            cmd += '--ctf_zernike5 '

        self.info(msg)
        self.runProgram(argsDict, MCORE, None, othersCmds=cmd)

    def tsCtfEstimation(self, tsSr):
        """CTF estimation"""

        self.info(">>> Generating ctf estimation...")
        settingFile = self._getExtraPath(TILTSERIE_SETTINGS)
        argsDict = {
            "--settings": os.path.abspath(settingFile),
            "--range_high": tsSr * 3,
            "--range_low": tsSr * 4,
        }
        try:
            self.runProgram(argsDict, WARP_TOOLS, TS_CTF)
        except Exception:
            self.info(">>> Error generating ctf estimation file...")

    def updateCTFValues(self):
        inputTs = self.getInputSetTS()
        for ts in inputTs.iterItems():
            ctfTomoSeries = self.getInputSetOfCtfTomoSeries().getItem('_tsId', ts.getTsId())
            processingFolder = os.path.abspath(self._getExtraPath(TILTSERIES_FOLDER))
            defocusFilePath = os.path.join(processingFolder, ts.getTsId() + '.xml')
            updateCtFXMLFile(defocusFilePath, ctfTomoSeries, ts)

    def tsImportAligments(self):
        self.info(">>> Starting import aligments...")
        processingFolder = os.path.abspath(self._getExtraPath(TILTSERIES_FOLDER))
        tiltstackFolder = os.path.join(processingFolder, 'tiltstack')
        angpix = self.inputSet.get().getSamplingRate()
        settingFile = self._getExtraPath(TILTSERIE_SETTINGS)
        argsDict = {
            "--settings": os.path.abspath(settingFile),
            '--alignments': os.path.abspath(tiltstackFolder),
            "--alignment_angpix": angpix
        }
        cmd = ' '.join(['%s %s' % (k, v) for k, v in argsDict.items()])
        self.runJob(self.getPlugin().getProgram(WARP_TOOLS, TS_IMPORT_ALIGNMENTS), cmd, executable='/bin/bash')

    @staticmethod
    def _invertTiltAngles(tltPath):
        with open(tltPath, 'r') as f:
            angles = [
                float(line.strip())
                for line in f
                if line.strip()
            ]

        with open(tltPath, 'w') as f:
            for angle in angles:
                f.write(f'{-angle}\n')

    def createImodFiles(self, ts):
        processingFolder = os.path.abspath(self._getExtraPath(TILTSERIES_FOLDER))
        tiltstackFolder = os.path.join(processingFolder, 'tiltstack', ts.getTsId())
        pwutils.makePath(tiltstackFolder)

        ts.writeImodFiles(tiltstackFolder, delimiter=' ')

        tltPath = os.path.join(tiltstackFolder, f'{ts.getTsId()}.tlt')
        self._invertTiltAngles(tltPath)

    def createOutputStep(self):
        self.info(">>> Creating outputs...")
        inputTs = self.getInputSetTS()
        for ts in inputTs.iterItems(iterate=False):
            self.createOutputCTF(ts)
        self.createOutputAverage()
        self.createOutputMask()
        self.createOutputParticles()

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
            # Use the first matching folder (you can modify this logic if needed)

        particlesPath = os.path.join(processingFolder, PROCESSING_SPECIES_PARTICLES)
        sourceTable = emtools.metadata.StarFile(particlesPath).getTable('')
        outputFolder = self._getExtraPath(MATCHING_FOLDER)
        pwutils.makePath(outputFolder)

        groupedRows = defaultdict(list)
        for row in sourceTable:
            micrographName = row.wrpSourceName
            groupedRows[micrographName].append(row)

        for micrographName, rows in groupedRows.items():
            cleanName = os.path.splitext(os.path.basename(micrographName))[0]
            outputFilePath = os.path.join(outputFolder, f"{cleanName}.star")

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
            angpix = self.angpix_resample.get()

            for row in rows:
                rowData = row._asdict()

                coordX = self._getTemporalMean(rowData, 'wrpCoordinateX')
                coordY = self._getTemporalMean(rowData, 'wrpCoordinateY')
                coordZ = self._getTemporalMean(rowData, 'wrpCoordinateZ')

                angleRot = self._getTemporalMean(rowData, 'wrpAngleRot')
                angleTilt = self._getTemporalMean(rowData, 'wrpAngleTilt')
                anglePsi = self._getTemporalMean(rowData, 'wrpAnglePsi')

                rowValues = [
                    coordX / (angpix * self.x_dimension.get()),
                    coordY / (angpix * self.y_dimension.get()),
                    coordZ / (angpix * self.tomo_thickness.get()),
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
        tsSet = self.inputSet.get()
        boxSize = self.AverageSubTomogram.getDim()[0]
        acq = tsSet.getAcquisition()
        relionFolder = self._getExtraPath(RELION_FOLDER)
        are2dStacks = True

        psubtomoSet = createSetOfRelionPSubtomograms(self._getPath(),
                                                     os.path.join(relionFolder, OPTIMISATION_SET_STAR),
                                                     coordSet,
                                                     template='pseudosubtomograms%s.sqlite',
                                                     tsSamplingRate=angpix,
                                                     relionBinning=angpix / tsSet.getSamplingRate(),
                                                     boxSize=boxSize,
                                                     are2dStacks=are2dStacks,
                                                     acquisition=acq)

        modifyStarFileMultiTable(os.path.join(relionFolder, MATCHING_PARTICLES_STAR),
                                 '_rlnImageName', lambda v: self.normalizeParticlesPath(v))
        modifyStarFileMultiTable(os.path.join(relionFolder, MATCHING_TOMOGRAMS_STAR),
                                 '_rlnTomoTiltSeriesName', lambda v: self.normalizeTomogramsPath(v))
        # Fill the set with the generated particles
        readSetOfPseudoSubtomograms(psubtomoSet)
        outDict = {OUTPUT_RELION_PARTICLES: psubtomoSet}
        self._defineOutputs(**outDict)

    def exportParticles(self):
        self.info(">>> Exporting particles...")
        settingFile = self._getExtraPath(TILTSERIE_SETTINGS)
        matchinFolder = self._getExtraPath(MATCHING_FOLDER)
        output = self._getExtraPath(RELION_FOLDER)
        pwutils.makePath(output)
        boxSixe = self.AverageSubTomogram.getDim()[0]
        argsDict = {
            "--settings": os.path.abspath(settingFile),
            "--input_directory": matchinFolder,
            "--input_pattern": "*.star",
            "--output_star": os.path.join(output, 'matching.star'),
            "--output_angpix": self.angpix_resample.get(),
            "--box": boxSixe,
            "--diameter": self.diameter.get(),
        }
        cmd = '--relative_output_paths --normalized_coords --2d'
        self.runProgram(argsDict, WARP_TOOLS, TS_EXPORT_PARTICLES, othersCmds=cmd)

    def createOutputAverage(self):
        processingFolder = self.getProcessingFolder()

        if not processingFolder:
            raise FileNotFoundError(f"No folder found matching the pattern: {MATCHING_PROCESSING_SPECIES_PATTERN}")

        # Output volume
        vol = AverageSubTomogram()
        sourceVolName = os.path.join(processingFolder, PROCESSING_SPECIES_AVERAGE)
        sourceHalf1 = os.path.join(processingFolder, PROCESSING_SPECIES_HALF1)
        sourceHalf2 = os.path.join(processingFolder, PROCESSING_SPECIES_HALF2)
        volName = self._getPath(PROCESSING_SPECIES_AVERAGE)
        half1 = self._getPath(PROCESSING_SPECIES_HALF1)
        half2 = self._getPath(PROCESSING_SPECIES_HALF2)

        pwutils.copyFile(sourceVolName, volName)
        pwutils.copyFile(sourceHalf1, half1)
        pwutils.copyFile(sourceHalf2, half2)

        fixVolume(volName)  # Fix header for xmipp to consider it a volume instead of a stack
        fixVolume(half1)
        fixVolume(half2)
        vol.setFileName(volName)
        sr = self.angpix_resample.get()
        vol.setSamplingRate(sr)
        vol.setHalfMaps([half1, half2])
        self._defineOutputs(**{OUPUT_AVERAGE_SUBTOMOGRAM: vol})
        processingFolder = self.getProcessingFolder()
        speciesFile = os.path.join(processingFolder, PROCESSING_SPECIES_SPECIES)
        self.globalResolution.set(extractGlobalResolution(speciesFile))

    def createOutputMask(self):
        processingFolder = self.getProcessingFolder()
        if not processingFolder:
            raise FileNotFoundError(f"No folder found matching the pattern: {MATCHING_PROCESSING_SPECIES_PATTERN}")

        volMask = VolumeMask()
        sourceMaskFilePath = os.path.join(processingFolder, PROCESSING_SPECIES_MASK)
        maskFilePath = self._getPath(PROCESSING_SPECIES_MASK)
        pwutils.copyFile(sourceMaskFilePath, maskFilePath)
        fixVolume(maskFilePath)
        volMask.setFileName(maskFilePath)
        sr = self.angpix_resample.get()
        volMask.setSamplingRate(sr)
        self._defineOutputs(**{OUTPUT_MASK_SUBTOMOGRAM: volMask})

    def getProcessingFolder(self):
        # Return the first matching folder (you can modify this logic if needed)
        matchingFolder = ''
        mFolder = self._getExtraPath(M_RESULT_FOLDER)
        speciesFolder = os.path.join(mFolder, SPECIES_FOLDER)
        if os.path.exists(speciesFolder):
            # Search for folder matching the pattern "processing_especies_*"
            folderPattern = os.path.join(speciesFolder, MATCHING_PROCESSING_SPECIES_PATTERN)
            matchingFolder = glob.glob(folderPattern)
            matchingFolder = matchingFolder[0]
        return matchingFolder

    def createOutputCTF(self, ts):
        tsId = ts.getTsId()
        processingFolder = os.path.abspath(self._getExtraPath(TILTSERIES_FOLDER))
        psdStack = os.path.join(processingFolder, POWERSPECTRUM_FOLDER, tsId + '.mrc')

        if ts.isEnabled():
            outputSetOfCTFTomoSeries = self.getOutputSetOfCTFTomoSeries(OUTPUT_CTF_SERIE)

            newCTFTomoSeries = CTFTomoSeries(tsId=tsId)
            newCTFTomoSeries.copyInfo(ts)
            newCTFTomoSeries.setTiltSeries(ts)
            outputSetOfCTFTomoSeries.append(newCTFTomoSeries)

            defocusFilePath = os.path.join(processingFolder, tsId + '.xml')
            ctfData, gridCtfData = parseCtfXMLFile(defocusFilePath)

            defaultDefocusDelta = float(ctfData['DefocusDelta']) * 1e4
            defaultDefocusAngle = float(ctfData['DefocusAngle'])

            tiltImages = sorted(
                (ti for ti in ts.iterItems(iterate=False) if ti.isEnabled()),
                key=lambda ti: ti.getTiltAngle()
            )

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

                defocusU = defocus + defocusDelta / 2
                defocusV = defocus - defocusDelta / 2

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
                newCTFTomo.setPsdFile(f"{itemIndex}@{psdStack}")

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
            tsSet = self.inputSet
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

    def _summary(self):
        summary = []
        if hasattr(self, 'globalResolution') and self.globalResolution.get() is not None:
            summary.append("* Global Resolution: %s Å" % self.globalResolution.get())
        return summary

    def _cleanExtraFiles(self):
        versionsFolder = os.path.join(self.getProcessingFolder(), 'versions')
        pwutils.cleanPath(versionsFolder)
