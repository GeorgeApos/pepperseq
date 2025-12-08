import subprocess
import os
import sys

def check_file_exists(path, name):
    if not os.path.isfile(path):
        print(f"❌ ERROR: {name} not found at: {path}")
        sys.exit(1)
    else:
        print(f"✔ {name} found: {path}")

def check_bam_validity(bam_file):
    print("🔍 Checking BAM file validity...")

    try:
        result = subprocess.run(
            ["samtools", "quickcheck", bam_file],
            stderr=subprocess.PIPE
        )
        if result.returncode != 0:
            print("❌ BAM file is corrupted or truncated!")
            sys.exit(1)
        else:
            print("✔ BAM file is valid.")

    except FileNotFoundError:
        print("❌ samtools is not installed. Install it in WSL:\n   sudo apt install samtools")
        sys.exit(1)

def detect_paired_end(bam_file):
    print("🔍 Detecting paired-end vs single-end...")
    try:
        p = subprocess.Popen(
            ["samtools", "view", "-f", "1", bam_file],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE
        )
        # If any reads match flag 1 (paired)
        for i, line in enumerate(p.stdout):
            print("✔ Detected paired-end reads.")
            return True
        print("✔ Detected single-end reads.")
        return False
    except Exception as e:
        print(f"❌ Could not detect read type: {e}")
        sys.exit(1)

def validate_gtf(gtf_file):
    print("🔍 Validating GTF format...")
    with open(gtf_file, "r") as f:
        for i, line in enumerate(f):
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) != 9:
                print(f"❌ Invalid GTF format on line {i+1}: expected 9 columns, found {len(fields)}")
                sys.exit(1)
            break
    print("✔ GTF format OK (9 columns detected).")

def run_featurecounts(bam_file, gtf, output_dir, threads=4):
    # 1. Validate inputs
    check_file_exists(bam_file, "BAM file")
    check_file_exists(gtf, "GTF file")
    validate_gtf(gtf)
    check_bam_validity(bam_file)

    # 2. Detect paired-end status
    paired = detect_paired_end(bam_file)
    p_flag = ["-p"] if paired else []

    # 3. Prepare output directory
    if output_dir.strip() == "":
        output_dir = "./featurecounts_output"
    os.makedirs(output_dir, exist_ok=True)

    output_file = os.path.join(output_dir, "counts.txt")

    # 4. Build featureCounts command
    cmd = [
        "featureCounts",
        "-T", str(threads),
        "-a", gtf,
        "-o", output_file,
    ] + p_flag + [bam_file]

    print("\n🚀 Running featureCounts:")
    print("   " + " ".join(cmd))
    print()

    # 5. Run featureCounts
    try:
        subprocess.run(cmd, check=True)
        print("\n🎉 SUCCESS: featureCounts completed.")
        print(f"📄 Output written to: {output_file}\n")
        return output_file
    except subprocess.CalledProcessError as e:
        print("\n❌ featureCounts FAILED.")
        print(f"Command was: {' '.join(cmd)}")
        print(f"Error: {e}")
        sys.exit(1)


def run_featurecounts_pipeline(**kwargs):
    return run_featurecounts(**kwargs)
