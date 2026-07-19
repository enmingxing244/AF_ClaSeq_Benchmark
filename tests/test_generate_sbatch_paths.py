"""Regression tests for the raw-data/run-record boundary in Slurm jobs."""

import tempfile
import unittest
from pathlib import Path

from scripts import generate_sbatch


class GenerateSbatchPathTests(unittest.TestCase):
    def test_jobs_and_logs_are_outside_scientific_output_tree(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw_dir = root / "raw_data" / "Example"
            scheduler_dir = root / "run_records" / "Example" / "scheduler"
            fasta = root / "input.fasta"
            msa = root / "input.a3m"
            fasta.write_text(">example\nACDEFGHIK\n", encoding="utf-8")
            msa.write_text(">example\nACDEFGHIK\n", encoding="utf-8")

            cfg = {
                "case_name": "Example",
                "raw_data_dir": str(raw_dir),
                "input": {
                    "fasta": str(fasta),
                    "msa": str(msa),
                    "sequence": "ACDEFGHIK",
                },
                "slurm": {
                    "account": "TEST_ACCOUNT",
                    "gpus_per_node": 1,
                    "cpus_per_task": 2,
                },
                "packages": {
                    "bioemu": {
                        "repo_dir": "packages/bioemu",
                        "conda_env": "envs/bioemu",
                        "num_samples": 2,
                        "ckpt_version": "test",
                    },
                    "alphaflow": {
                        "repo_dir": "packages/alphaflow",
                        "conda_env": "envs/alphaflow",
                        "weights": "weights/test.pt",
                        "samples": 2,
                        "time": "01:00:00",
                    },
                    "cfold": {
                        "repo_dir": "packages/Cfold",
                        "conda_env": "envs/cfold",
                        "params": "params.npy",
                        "num_recycles": 1,
                        "num_samples_per_cluster": 1,
                    },
                    "speach_af": {
                        "conda_env": "envs/speach_af",
                        "colabfold_env": "envs/colabfold",
                        "window": 11,
                        "proximity": 4,
                        "num_seeds": 1,
                    },
                    "alphafold3": {
                        "conda_env": "envs/af3",
                        "source_dir": "packages/alphafold3",
                        "model_dir": "raw_data/shared/alphafold3_models",
                        "db_dir": "raw_data/shared/alphafold3_database",
                        "time": "01:00:00",
                    },
                    "af_cluster": {
                        "conda_env": "envs/af_cluster",
                        "repo_dir": "packages/af_cluster",
                        "colabfold_env": "envs/colabfold",
                    },
                },
            }
            cfg = generate_sbatch._resolve_job_config_paths(cfg)

            generators = {
                "bioemu": generate_sbatch.generate_bioemu_sbatch,
                "alphaflow": generate_sbatch.generate_alphaflow_sbatch,
                "cfold": generate_sbatch.generate_cfold_sbatch,
                "speach_af": generate_sbatch.generate_speach_af_sbatch,
                "alphafold3": generate_sbatch.generate_af3_sbatch,
                "af_cluster": generate_sbatch.generate_af_cluster_sbatch,
            }

            for method, generator in generators.items():
                path = Path(generator(cfg, str(raw_dir), str(scheduler_dir)))
                self.assertEqual(path.parent, scheduler_dir / method)
                text = path.read_text(encoding="utf-8")
                self.assertNotIn("conda activate envs/", text)
                directives = [
                    line
                    for line in text.splitlines()
                    if line.startswith("#SBATCH --output=")
                    or line.startswith("#SBATCH --error=")
                ]
                self.assertTrue(directives)
                for directive in directives:
                    self.assertTrue(
                        str(scheduler_dir / method) in directive
                        or "__SPAF_RUN_DIR__" in directive
                        or "__AFC_RUN_DIR__" in directive,
                        directive,
                    )

            self.assertEqual(list(raw_dir.rglob("*.sbatch")), [])


if __name__ == "__main__":
    unittest.main()
