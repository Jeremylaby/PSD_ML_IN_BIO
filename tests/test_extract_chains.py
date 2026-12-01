from utils.extract_chains import extract_chain, process

# Entity 1 has two chains: label A (auth X, 2 CA) and label B (auth A, 3 CA).
# Author numbering starts at 101, label numbering at 1; chain B has a gap at
# label 2, a selenomethionine (MSE) and a CA with two alternative locations.
# Label C is a ligand (entity 2).
ATOMS = [
    # group, id, el, atom, alt, comp, asym, entity, seq, x, occ, auth_seq, auth_asym
    ("ATOM", 1, "C", "CA", ".", "ALA", "A", 1, 1, 0.0, 1.0, 101, "X"),
    ("ATOM", 2, "C", "CA", ".", "GLY", "A", 1, 2, 1.0, 1.0, 102, "X"),
    ("ATOM", 3, "N", "N", ".", "ALA", "B", 1, 1, 2.0, 1.0, 101, "A"),
    ("ATOM", 4, "C", "CA", ".", "ALA", "B", 1, 1, 3.0, 1.0, 101, "A"),
    ("ATOM", 5, "H", "HA", ".", "ALA", "B", 1, 1, 3.5, 1.0, 101, "A"),
    ("HETATM", 6, "C", "CA", ".", "MSE", "B", 1, 3, 4.0, 1.0, 103, "A"),
    ("ATOM", 7, "C", "CA", "A", "LYS", "B", 1, 4, 5.0, 0.7, 104, "A"),
    ("ATOM", 8, "C", "CA", "B", "LYS", "B", 1, 4, 9.0, 0.3, 104, "A"),
    ("HETATM", 9, "ZN", "ZN", ".", "ZN", "C", 2, ".", 6.0, 1.0, 201, "A"),
]
CIF = "data_TEST\n#\nloop_\n_struct_asym.id\n_struct_asym.entity_id\nA 1\nB 1\nC 2\n#\nloop_\n" + "".join(
    f"_atom_site.{field}\n" for field in (
        "group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
        "label_asym_id", "label_entity_id", "label_seq_id", "pdbx_PDB_ins_code", "Cartn_x",
        "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv", "auth_seq_id", "auth_comp_id",
        "auth_asym_id", "auth_atom_id", "pdbx_PDB_model_num")
) + "".join(
    f"{g} {i} {el} {a} {alt} {comp} {asym} {ent} {seq} ? {x} 0.0 0.0 {occ} 10.0 {aseq} {comp} {aasym} {a} 1\n"
    for g, i, el, a, alt, comp, asym, ent, seq, x, occ, aseq, aasym in ATOMS
) + "#\n"


def test_extract_chain_picks_entity_chain_with_most_ca(tmp_path):
    cif = tmp_path / "TEST.cif"
    cif.write_text(CIF)
    label_chain, n_chains, residues = extract_chain(cif, "1")
    assert (label_chain, n_chains) == ("B", 2)
    assert [r.id[1] for r in residues] == [1, 3, 4]  # label numbering, gap kept


def test_process_writes_label_numbered_chain_a(tmp_path):
    (tmp_path / "TEST.cif").write_text(CIF)
    row = process(("TEST_1", tmp_path, tmp_path, "AGMK", False))
    assert row["observed_residues"] == 3 and row["sequence_mismatches"] == 0
    assert (row["first_residue"], row["last_residue"]) == (1, 4)

    atoms = (tmp_path / "TEST_1.pdb").read_text().splitlines()[:-2]  # without TER, END
    assert all(len(l) == 80 and l.startswith("ATOM  ") and l[21] == "A" for l in atoms)
    assert [(l[12:16], l[17:20], int(l[22:26])) for l in atoms] == [
        (" N  ", "ALA", 1), (" CA ", "ALA", 1), (" CA ", "MSE", 3), (" CA ", "LYS", 4),
    ]  # no hydrogen, MSE as ATOM, one altloc
    assert float(atoms[-1][30:38]) == 5.0  # altloc with the highest occupancy


def test_process_reports_sequence_mismatch_and_missing_entity(tmp_path):
    (tmp_path / "TEST.cif").write_text(CIF)
    assert process(("TEST_1", tmp_path, tmp_path, "AGWK", False))["sequence_mismatches"] == 1
    assert "no chain of entity 3" in process(("TEST_3", tmp_path, tmp_path, None, False))
