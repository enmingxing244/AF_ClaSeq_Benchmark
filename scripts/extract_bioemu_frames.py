#!/usr/bin/env python3
"""Extract individual PDB frames from BioEmu XTC trajectory output."""

import os
import sys
import argparse
import glob


def extract_frames(raw_dir, output_dir):
    """Extract XTC trajectory frames into individual PDB files."""
    os.makedirs(output_dir, exist_ok=True)

    xtc_file = os.path.join(raw_dir, "samples.xtc")
    top_file = os.path.join(raw_dir, "topology.pdb")

    if not os.path.exists(xtc_file) or not os.path.exists(top_file):
        print(f"ERROR: Expected samples.xtc and topology.pdb in {raw_dir}")
        sys.exit(1)

    try:
        import mdtraj as md
    except ImportError:
        print("mdtraj not installed. Trying MDAnalysis...")
        try:
            import MDAnalysis as mda
            u = mda.Universe(top_file, xtc_file)
            n_frames = len(u.trajectory)
            print(f"Extracting {n_frames} frames from {xtc_file}")
            for i, ts in enumerate(u.trajectory):
                out_path = os.path.join(output_dir, f"bioemu_sample_{i:04d}.pdb")
                u.atoms.write(out_path)
            print(f"Extracted {n_frames} PDB files to {output_dir}")
            return
        except ImportError:
            print("ERROR: Neither mdtraj nor MDAnalysis available.")
            print("Install with: pip install mdtraj  OR  pip install MDAnalysis")
            sys.exit(1)

    traj = md.load(xtc_file, top=top_file)
    n_frames = traj.n_frames
    print(f"Extracting {n_frames} frames from {xtc_file}")

    for i in range(n_frames):
        out_path = os.path.join(output_dir, f"bioemu_sample_{i:04d}.pdb")
        traj[i].save_pdb(out_path)

    print(f"Extracted {n_frames} PDB files to {output_dir}")


def main():
    parser = argparse.ArgumentParser(description="Extract BioEmu XTC frames to PDB")
    parser.add_argument("raw_dir", help="Directory containing samples.xtc and topology.pdb")
    parser.add_argument("output_dir", help="Directory to write individual PDB files")
    args = parser.parse_args()

    extract_frames(args.raw_dir, args.output_dir)


if __name__ == "__main__":
    main()
