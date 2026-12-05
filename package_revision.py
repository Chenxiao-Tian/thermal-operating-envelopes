"""Package the verified revision without transient render or upload files."""
from pathlib import Path
import hashlib
import json
import shutil
import zipfile

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "deliverables"

LITE_ARRAYS = {
    "data/revision_engineering/bi2p0_n64.npz",
    "data/revision_enrichment/dirichlet_c10_n16_to_64_capacity.npz",
    "data/revision_enrichment/robin_bi2p0_c10_n16_to_64_all_field.npz",
    "data/revision_twofield/robin_bi2p0_c10_n16_to_64.npz",
}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def collect_files():
    paths = list(ROOT.glob("*.py"))
    paths += [ROOT / "README.md", ROOT / "requirements.txt"]
    paths += list((ROOT / "manuscript").glob("*.tex"))
    paths += [p for p in (ROOT / "figures").glob("*")
              if p.suffix in {".pdf", ".svg", ".png"}]
    paths += [p for p in (ROOT / "data").rglob("*")
              if p.suffix in {".npz", ".json", ".csv"}]
    paths += [p for p in (ROOT / "notes").glob("*")
              if p.suffix in {".md", ".json", ".txt"}]
    paths += [OUT / name for name in (
        "Thermal_Operating_Envelopes.pdf", "Review_and_Revision_CN.pdf",
        "Highlights.docx", "Meta_Prompt.md", "Package_Contents.md",
    )]
    return sorted(set(paths))


def manifest(paths, kind):
    return {
        "revision_date": "2026-12-05",
        "title": "Shared Ritz enrichment for nested finite-element thermal operating envelopes",
        "package_kind": kind,
        "primary_latex": "manuscript/Thermal_Operating_Envelopes_Revised.tex",
        "authors": ["Chenxiao Tian", "Zehui Zhu (Loris)"],
        "author_affiliations": {"Chenxiao Tian": "Princeton University",
                                "Zehui Zhu (Loris)": "University of Toronto"},
        "equal_first_authorship": True,
        "files": [{"path": p.relative_to(ROOT).as_posix(),
                   "bytes": p.stat().st_size, "sha256": sha256(p)} for p in paths],
    }


def make_archive(paths, target, kind):
    record = manifest(paths, kind)
    serialized = json.dumps(record, ensure_ascii=False, indent=2) + "\n"
    # Writing the existing path retains its local Library identity metadata.
    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED,
                         compresslevel=6, allowZip64=True) as archive:
        for path in paths:
            archive.write(path, "thermal_paper/" + path.relative_to(ROOT).as_posix())
        archive.writestr("thermal_paper/MANIFEST.json", serialized)
    with zipfile.ZipFile(target) as archive:
        bad_member = archive.testzip()
        if bad_member:
            raise RuntimeError("Archive CRC verification failed: " + bad_member)
        assert len(archive.namelist()) == len(paths) + 1
    receipt = {"file": target.name, "bytes": target.stat().st_size,
               "sha256": sha256(target), "members": len(paths) + 1,
               "crc_verification": "passed"}
    print(json.dumps(receipt), flush=True)
    return record, receipt


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (ROOT / "tmp").mkdir(parents=True, exist_ok=True)
    shutil.copyfile(ROOT / "manuscript/Thermal_Operating_Envelopes_Revised.pdf",
                    OUT / "Thermal_Operating_Envelopes.pdf")
    shutil.copyfile(ROOT / "manuscript/Review_and_Revision_CN.pdf",
                    OUT / "Review_and_Revision_CN.pdf")
    paths = collect_files()
    lite = [p for p in paths if p.suffix != ".npz"
            or p.relative_to(ROOT).as_posix() in LITE_ARRAYS]
    _, lite_receipt = make_archive(lite, OUT / "Manuscript_and_Figures.zip",
                                   "manuscript, code, figures, metrics, and four plotting arrays")
    full_manifest, full_receipt = make_archive(
        paths, OUT / "Thermal_Operating_Envelopes_Source.zip",
        "complete manuscript, source code, figures, and all archived numerical arrays")
    (OUT / "Archive_Manifest.json").write_text(
        json.dumps(full_manifest, ensure_ascii=False, indent=2) + "\n")
    (ROOT / "tmp/revision_package_receipts.json").write_text(
        json.dumps([lite_receipt, full_receipt], indent=2) + "\n")


if __name__ == "__main__":
    main()
