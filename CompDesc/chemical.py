from os import path, remove

from rdkit import Chem
from rdkit.Chem import AllChem, Draw

from . import fingerprints
from . import io
from . import knime
from . import prep
from . import registry

_PNG_ERROR = "ERROR: PNG Generation"
_PNG_SIZE = (500, 500)


def _draw_png(mol, path_out, bg):
    if bg == "white":
        Draw.MolToFile(mol, path_out, size=_PNG_SIZE)
        return True
    try:
        from rdkit.Chem.Draw import rdMolDraw2D
        drawer_cls = rdMolDraw2D.MolDraw2DCairo
    except (ImportError, AttributeError):
        return False
    try:
        drawer = drawer_cls(*_PNG_SIZE)
        drawer.drawOptions().clearBackground = False
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        payload = drawer.GetDrawingText()
    except Exception:
        return False
    if isinstance(payload, str):
        payload = payload.encode("latin1")
    with open(path_out, "wb") as handle:
        handle.write(payload)
    return True


class CompDesc:

    def __init__(self, input, prdesc, update=0, p_salts=""):
        self.input = input
        self.err = 0
        self.log = ""
        self.prdesc = prdesc
        self.update = update
        self.p_salts = p_salts
        self.isfrag = 0

    def prepChem(self):
        smi = prep.prepInput(self.input)
        if "Error" in smi:
            self.err = 1
            self.log = self.log + "Error: no chemical prepared\n"
        else:
            self.smiIn = smi
            smiClean = prep.prepSMI(smi, defnFilename=self.p_salts)
            if "Error" in smiClean:
                self.err = 1
                self.log = self.log + smiClean + "\n"
            elif "Mixture" in smiClean:
                self.err = 1
                self.isfrag = 1
                self.smi = smiClean.split(": ")[-1]
            else:
                self.smi = smiClean
                self.mol = Chem.MolFromSmiles(smiClean)

    def writeSMIClean(self):
        prSMI = io.createFolder(self.prdesc + "SMI/")
        if "smi" not in self.__dict__ and self.err == 0:
            self.prepChem()

        self.generateInchiKey()
        pfilout = prSMI + str(self.inchikey) + ".smi"
        if not path.exists(pfilout):
            filout = open(pfilout, "w")
            filout.write(self.smi)
            filout.close()
        return pfilout

    def computePNG(self, prPNG="", bg="white"):
        if self.err == 1:
            return _PNG_ERROR

        if "inchikey" not in self.__dict__:
            self.generateInchiKey()
        if self.err == 1:
            return _PNG_ERROR

        if prPNG == "":
            prPNG = io.createFolder(self.prdesc + "PNG/")
            prSMILES = io.createFolder(self.prdesc + "SMI/")
        else:
            prSMILES = io.createFolder(prPNG + "SMI/")

        pSMILES = prSMILES + self.inchikey + ".smi"
        pPNG = prPNG + self.inchikey + ".png"
        if path.exists(pPNG):
            return pPNG

        if not path.exists(pSMILES):
            fSMI = open(pSMILES, "w")
            fSMI.write(str(self.smi))
            fSMI.close()

        if "mol" not in self.__dict__ or self.mol is None:
            self.err = 1
            return _PNG_ERROR
        try:
            drawn = _draw_png(self.mol, pPNG, bg)
        except Exception:
            drawn = False
        if drawn and path.exists(pPNG):
            return pPNG
        self.err = 1
        return _PNG_ERROR

    def generateInchiKey(self):

        if "inchikey" not in self.__dict__:
            if "mol" not in self.__dict__:
                self.prepChem()
            if self.err == 0:
                try:
                    self.inchi = Chem.inchi.MolToInchi(self.mol)
                    self.inchikey = Chem.inchi.InchiToInchiKey(self.inchi)
                except Exception:
                    self.err = 1
                    return 0
            else:
                self.err = 1
                return 0

        if self.inchikey is None:
            self.err = 1
            return 0

        return self.inchikey

    def computeAll2D(self):

        if "inchikey" not in self.__dict__:
            self.generateInchiKey()

        if self.err == 1:
            return

        pr2D = self.prdesc + "2D/"
        pdesc2D = pr2D + self.inchikey + ".csv"

        if self.update == 1:
            try: remove(pdesc2D)
            except Exception: pass

        if path.exists(pdesc2D) and path.getsize(pdesc2D) > 0:
            self.all2D = io.loadMatrixToDict(pdesc2D)
            return

        self.all2D = {}
        for attr, values in registry.compute_2d(self.mol):
            setattr(self, attr, values)
            self.all2D.update(values)

    def set3DChemical(self, psdf3D="", w=0):

        if "psdf3D" in self.__dict__ or psdf3D != "":
            self.coords = io.parseSDFfor3DdescComputation(psdf3D)
            return

        prSDF3D = io.createFolder(self.prdesc + "SDF3D/")
        prMOLCLEAN = io.createFolder(self.prdesc + "MOLCLEAN/")

        if "inchikey" not in self.__dict__:
            self.generateInchiKey()
        if self.err == 1:
            return
        pmol = prMOLCLEAN + self.inchikey + ".mol"
        psdf3D = prSDF3D + self.inchikey + ".sdf"

        if self.update == 1:
            try: remove(pmol)
            except Exception: pass
            try: remove(psdf3D)
            except Exception: pass

        if path.exists(pmol) and path.exists(psdf3D):
            self.coords = io.parseSDFfor3DdescComputation(psdf3D)
            self.psdf3D = psdf3D
            self.mol3D = Chem.MolFromMolFile(pmol)
            return

        molH = Chem.AddHs(self.mol)
        err = AllChem.EmbedMolecule(molH, randomSeed=0xf00d)
        if err == 1:
            self.err = 1
            print("ERROR 3D generation")
            return

        Chem.MolToMolBlock(molH)
        self.mol3D = molH

        if w == 1:
            with Chem.SDWriter(psdf3D) as writer:
                writer.write(self.mol3D)

        self.coords = io.parseSDFfor3DdescComputation(Chem.MolToMolBlock(self.mol3D))
        l_y = [atom[2] for atom in self.coords]
        if l_y[0] == 0.0 and l_y[-1] == 0.0:
            self.err = 1
        else:
            self.psdf3D = psdf3D

    def computeAll3D(self):
        pr3D = io.createFolder(self.prdesc + "3D/")

        if self.err == 1:
            return

        if "inchikey" not in self.__dict__:
            self.generateInchiKey()
        pdesc3D = pr3D + self.inchikey + ".csv"
        if self.update == 1:
            try: remove(pdesc3D)
            except Exception: pass

        if path.exists(pdesc3D) and path.getsize(pdesc3D) > 0:
            self.all3D = io.loadMatrixToDict(pdesc3D)
            return

        self.all3D = {}
        for attr, values in registry.compute_3d(self.coords, self.mol3D):
            setattr(self, attr, values)
            self.all3D.update(values)

    def writeSDF(self, psdf, name):

        if "mol" not in self.__dict__:
            print("No mol load")
            return 1

        if path.exists(psdf) and path.getsize(psdf) > 100:
            fsdf = open(psdf, "a")
            fsdf.write("\n$$$$\n")
        else:
            fsdf = open(psdf, "w")

        molH = Chem.AddHs(self.mol)
        fsdf.write(str(name) + "\n" + Chem.MolToMolBlock(molH)[1:])
        fsdf.close()

    def writeMatrix(self, typedesc):
        if typedesc == "2D":
            pr2D = io.createFolder(self.prdesc + "2D/")
            if "all2D" in self.__dict__:
                io.writeDescriptorMatrix(pr2D + self.inchikey + ".csv", self.all2D)

        if typedesc == "3D":
            pr3D = io.createFolder(self.prdesc + "3D/")
            if "all3D" in self.__dict__:
                io.writeDescriptorMatrix(pr3D + self.inchikey + ".csv", self.all3D)

    def getLdesc(self, typeDesc):
        """Get list of descriptor"""
        return registry.descriptor_names(typeDesc)

    def convertDesc2DtoKnimeDesc(self):
        if "all2D" not in self.__dict__:
            self.err = 1
            print("No descriptors computed")
            return
        self.all2D = knime.to_knime(self.all2D)

    def computeFP(self, typeFP):

        if "mol" not in self.__dict__:
            self.log = self.log + "No smiles prepared\n"
            self.err = 1
        else:
            self.d_FP = fingerprints.compute_fingerprints(self.mol, typeFP)

    def computeSimilarityFP(self, c_chem, typeFP, typeMetric):
        if typeMetric not in fingerprints.METRICS:
            return None
        try:
            return fingerprints.similarity(self.d_FP[typeFP], c_chem.d_FP[typeFP], typeMetric)
        except Exception:
            print("Combination %s and %s not supported" % (typeFP, typeMetric))
            self.log = "%sCombination %s and %s not supported\n" % (self.log, typeFP, typeMetric)
            return "NA"
