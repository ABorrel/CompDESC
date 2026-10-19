import CompDesc


CYSTEINE = "N=C(O)[C@@H](N)CS"


def _chem(smiles, directory, **kwargs):
    return CompDesc.CompDesc(smiles, str(directory) + "/", **kwargs)


def test_invalid_input_sets_error(tmp_path):
    chem = _chem("--", tmp_path)
    chem.prepChem()
    assert chem.err == 1
    assert "Error" in chem.log


def test_connected_mercury_is_kept(tmp_path):
    chem = _chem("O=S(=O)(O)c1ccc([Hg])cc1", tmp_path)
    chem.prepChem()
    assert chem.err == 0
    assert chem.smi == "O=S(=O)(O)c1cc[c]([Hg])cc1"


def test_mixture_sets_fragment_flag(tmp_path):
    smiles = (
        "ClC1=CC2=C(C=C1Cl)C1=C(O2)C(Cl)=C(Cl)C(Cl)=C1Cl."
        "ClC1=CC2=C(C3=C(O2)C(Cl)=C(Cl)C(Cl)=C3)C(Cl)=C1Cl"
    )
    chem = _chem(smiles, tmp_path)
    chem.prepChem()
    assert chem.isfrag == 1
    assert chem.err == 1


def test_custom_salt_list_is_applied(tmp_path):
    salt_file = tmp_path / "salts.txt"
    salt_file.write_text("c1ccccc1\n")
    chem = _chem("c1ccccc1.CCCCO", tmp_path, p_salts=str(salt_file))
    chem.prepChem()
    assert chem.err == 0
    assert chem.smi == "CCCCO"


def test_2d_names_counts_and_table(tmp_path):
    chem = _chem(CYSTEINE, tmp_path)
    chem.prepChem()
    chem.computeAll2D()
    assert chem.err == 0
    assert list(chem.all2D) == chem.getLdesc("2D")
    assert chem.all2D["CCount"] == 3
    assert chem.all2D["NCount"] == 2
    assert chem.all2D["OCount"] == 1
    assert chem.all2D["SCount"] == 1

    chem.writeMatrix("2D")
    table = (tmp_path / "2D" / (chem.inchikey + ".csv")).read_text().splitlines()
    assert len(table) == 2
    assert table[0].split("\t") == list(chem.all2D)
    assert table[1].split("\t") == [str(chem.all2D[key]) for key in chem.all2D]


def test_update_refreshes_cached_2d_table(tmp_path):
    chem = _chem(CYSTEINE, tmp_path)
    chem.prepChem()
    chem.computeAll2D()
    chem.writeMatrix("2D")
    cached = tmp_path / "2D" / (chem.inchikey + ".csv")
    cached.write_text("FAKE\n1\n")

    cached_chem = _chem(CYSTEINE, tmp_path, update=0)
    cached_chem.prepChem()
    cached_chem.computeAll2D()
    assert cached_chem.all2D == {"FAKE": "1"}

    fresh = _chem(CYSTEINE, tmp_path, update=1)
    fresh.prepChem()
    fresh.computeAll2D()
    assert "CCount" in fresh.all2D
    assert "FAKE" not in fresh.all2D


def test_3d_names_and_table(tmp_path):
    chem = _chem("N=C(O)[C@@H](N)C", tmp_path)
    chem.prepChem()
    chem.set3DChemical()
    chem.computeAll3D()
    assert chem.err == 0
    assert list(chem.all3D) == chem.getLdesc("3D")

    chem.writeMatrix("3D")
    table = (tmp_path / "3D" / (chem.inchikey + ".csv")).read_text().splitlines()
    assert len(table) == 2
    assert table[0].split("\t") == list(chem.all3D)


def test_knime_names_include_amw(tmp_path):
    chem = _chem(CYSTEINE, tmp_path)
    chem.prepChem()
    chem.computeAll2D()
    chem.convertDesc2DtoKnimeDesc()
    assert "AMW" in chem.all2D
    assert list(chem.all2D) == chem.getLdesc("KNIME")


def test_fingerprint_similarity_is_a_unit_interval(tmp_path):
    left = _chem(CYSTEINE, tmp_path)
    right = _chem("CCCO", tmp_path)
    left.prepChem()
    right.prepChem()
    left.computeFP("All")
    right.computeFP("All")
    score = left.computeSimilarityFP(right, "Mol", "Tanimoto")
    assert isinstance(score, float)
    assert 0.0 <= score <= 1.0


def test_white_png_writes_image_and_smiles(tmp_path):
    chem = _chem("CCCCO", tmp_path)
    chem.prepChem()
    png_path = chem.computePNG(bg="white")
    assert png_path.endswith(chem.inchikey + ".png")
    assert open(png_path, "rb").read(8) == b"\x89PNG\r\n\x1a\n"
    smiles = (tmp_path / "SMI" / (chem.inchikey + ".smi")).read_text()
    assert smiles == chem.smi


def test_opera_descriptors_are_not_listed(tmp_path):
    chem = _chem("CCO", tmp_path)
    assert chem.getLdesc("OPERA") == []
    assert "MolWeight" not in chem.getLdesc("all")
    assert not hasattr(chem, "computeOperaDesc")
