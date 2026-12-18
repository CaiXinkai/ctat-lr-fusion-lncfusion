import gzip
import sys
import tempfile
import unittest
import subprocess
from pathlib import Path

V = Path(__file__).resolve().parents[1] / "scripts" / "v4"


class V4Test(unittest.TestCase):
    def test_pipeline(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            tier = d / "S.01_clustered_all.tsv"
            tier.write_text("cluster_id\tfusion_name\tleft_gene\tright_gene\tleft_breakpoint\tright_breakpoint\tsplice_type\tsupport_read_ids\n"
                            "S|PANCLUSTER|abc\tA--B\tA\tB\tchr1:100:+\tchr2:1:+\tONLY_REF_SPLICE\tr1\n")
            fq = d / "in.fq"
            fq.write_text("@r1\n" + "A"*200 + "\n+\n" + "I"*200 + "\n")
            def run(name, *args):
                subprocess.run([sys.executable, V / name, *args], check=True, stdout=subprocess.PIPE)
            stage = d / "input"
            run("prepare.py", stage, "--tier", tier, fq)
            self.assertIn(">r1", (stage / "S/core/fusion_isoforms.raw_reads.fa").read_text())
            if sys.platform == "win32":
                self.skipTest("mock minimap2 requires POSIX")
            mapper = d / "mapper"
            mapper.write_text("#!/bin/sh\nprintf 'r1\\t0\\tchr1\\t1\\t60\\t100M100S\\t*\\t0\\t0\\t*\\t*\\tNM:i:0\\nr1\\t2048\\tchr2\\t1\\t60\\t100S100M\\t*\\t0\\t0\\t*\\t*\\tNM:i:0\\n'\n")
            mapper.chmod(0o755)
            ref = d / "ref.fa"
            ref.write_text(">chr1\n" + "A"*100 + "\n>chr2\n" + "C"*100 + "\n")
            (d / "ref.fa.fai").write_text("chr1\t100\t6\t100\t101\nchr2\t100\t113\t100\t101\n")
            run("06.build_reference_projected_fusion_sequences.py", "--metadata-root", stage,
                "--hc-isoform-calls", stage / "calls.tsv", "--reference-fasta", ref,
                "--minimap2", mapper, "--keep-sam", "--output-dir", d)
            with gzip.open(d / "06_all_reference_projected_isoforms.fa.gz","rt") as f:
                header = f.readline().strip()
                self.assertEqual("".join(f.read().split()), "A"*100 + "C"*100)
            gtf = d / "tx.gtf"
            gtf.write_text("".join(f'chr{i}\tt\t{k}\t1\t100\t.\t+\t.\tgene_name "{g}"; transcript_id "{g}1";\n'
                                   for i,g in enumerate("AB",1) for k in ["exon","CDS"]))
            run("08_audit_fusion_terminal_evidence.py","--run-dir",d,"--gtf",gtf,"--output-dir",d)
            self.assertIn("TERMINAL_AND_CDS_SPAN_SUPPORTED",(d/"isoform_level_terminal_evidence.tsv").read_text())
            (d/"input.fa").write_text(header+"\n"+"A"*200+"\n")
            (d/"pep").write_text(header+".p1 ORF:1-150(+)\n"+"M"*50+"\n")
            run("14_characterize_final_orfs.py","--input-fasta",d/"input.fa","--pep",d/"pep","--output-dir",d)
            self.assertIn('"junction_crossing_orfs": 1',(d/"summary.json").read_text())
            for name, file in [("rna","06_reference_projected_isoform_audit.tsv.gz"),
                               ("terminal","isoform_level_terminal_evidence.tsv"),
                               ("characterization","final_orf_characterization.tsv")]:
                (d/name).mkdir()
                (d/name/file).symlink_to(d/file)
            run("report.py", d)
            self.assertIn("YES\tYES", (d/"isoform_orf.tsv").read_text())
