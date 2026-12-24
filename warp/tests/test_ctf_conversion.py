# Conversion of the astigmatism between Scipion (defocus U and V) and Warp (Defocus and
# DefocusDelta). It needs no datasets nor Warp.
import os
import tempfile
import unittest
import xml.etree.ElementTree as eTree
from types import SimpleNamespace

from warp import utils
from warp.utils import defocusUV2Warp, warp2DefocusUV, parseCtfXMLFile, updateCtFXMLFile

DEFOCUS = [(20104.0, 20000.0), (18000.0, 18600.0), (25000.0, 25000.0)]  # U, V in Å, per tilt


def _items(items):
    return SimpleNamespace(iterItems=lambda **kwargs: iter(items), getTsId=lambda: 'TS_1')


def _inputs():
    ctfs = [SimpleNamespace(getAcquisitionOrder=lambda i=i: i, isEnabled=lambda: True,
                            getDefocusU=lambda u=u: u, getDefocusV=lambda v=v: v,
                            getDefocusAngle=lambda: 30.0) for i, (u, v) in enumerate(DEFOCUS, 1)]
    tis = [SimpleNamespace(getAcquisitionOrder=lambda i=i: i, isEnabled=lambda: True,
                           getTiltAngle=lambda i=i: 3.0 * i) for i in range(1, len(DEFOCUS) + 1)]
    return _items(ctfs), _items(tis)


class TestWarpAstigmatism(unittest.TestCase):

    def _check(self, xmlFile):
        """DefocusDelta must be U - V, and reading it back must give the same U and V."""
        _, grids = parseCtfXMLFile(xmlFile)
        for i, (u, v) in enumerate(DEFOCUS):
            self.assertAlmostEqual(grids['DeltaNodes'][i], u - v, places=2)
            newU, newV = warp2DefocusUV(grids['Nodes'][i], grids['DeltaNodes'][i])
            self.assertAlmostEqual(newU, u, places=2)
            self.assertAlmostEqual(newV, v, places=2)

    def testConvention(self):
        # Warp: DefocusU|V = Defocus +|- DefocusDelta / 2
        self.assertEqual(warp2DefocusUV(20000.0, 104.0), (20052.0, 19948.0))
        self.assertEqual(defocusUV2Warp(20052.0, 19948.0), (20000.0, 104.0))

    def testUpdateXml(self):
        root = eTree.Element('TiltSeries')
        ctf = eTree.SubElement(root, 'CTF')
        for name in ('Defocus', 'DefocusDelta'):
            eTree.SubElement(ctf, 'Param', {'Name': name, 'Value': '0'})
        for name in ('GridCTF', 'GridCTFDefocusDelta', 'GridCTFDefocusAngle'):
            grid = eTree.SubElement(root, name)
            for z in range(len(DEFOCUS)):
                eTree.SubElement(grid, 'Node', {'Z': str(z), 'Value': '0'})
        with tempfile.TemporaryDirectory() as tmp:
            xmlFile = os.path.join(tmp, 'TS_1.xml')
            eTree.ElementTree(root).write(xmlFile)
            updateCtFXMLFile(xmlFile, *_inputs())
            self._check(xmlFile)

    @unittest.skipUnless(hasattr(utils, 'writeCtfXml'), 'writeCtfXml is not in this version')
    def testWriteXml(self):
        with tempfile.TemporaryDirectory() as tmp:
            xmlFile = os.path.join(tmp, 'TS_1.xml')
            utils.writeCtfXml(xmlFile, *_inputs(), [1, 2, 3], apix=1.7, voltage=300, cs=2.7,
                              amplitude=0.1, imageDimPix=(100, 100))
            self._check(xmlFile)


if __name__ == '__main__':
    unittest.main()
