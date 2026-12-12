"""data/mask_reference.py: contig names, masking across line ends, coordinates kept."""
import importlib.util
import io
import os

spec = importlib.util.spec_from_file_location(
    "mr", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "mask_reference.py"))
mr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mr)


def test_names():
    assert mr.ensembl_name("chr21") == "21" and mr.ensembl_name("chrM") == "MT"
    assert mr.ensembl_name("chr22_KI270734v1_random") == "KI270734.1"
    assert mr.ensembl_name("chrUn_KI270752v1") == "KI270752.1"
    assert mr.ensembl_name("chr10_KI270825v1_alt") is None


def test_regions(tmp_path):
    p = tmp_path / "x.bed"
    p.write_text("browser position chr21:1-2\n#c\nchr21\t3\t7\tfalse_duplication\nchr10_KI270825v1_alt\t0\t5\tc\n")
    r = mr.regions(str(p))
    assert r["21"] == [(3, 7, "false_duplication")] and len(r["Y"]) == 2 and set(r) == {"21", "Y"}


def test_mask_over_line_end():
    out = io.StringIO()
    done = mr.mask([">21 dna\n", "ACGTA\n", "CGNAC\n", "GT\n", ">22\n", "ACGTACG\n"], {"21": [(3, 9, "x")]}, out)
    assert out.getvalue() == ">21 dna\nACGNN\nNNNNC\nGT\n>22\nACGTACG\n"
    assert done["21"] == 5, "an N that was there is not counted"
