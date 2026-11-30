
import csv
import os
import matplotlib.pyplot as plt


def read_conservation_data(filename):
    """보존성 분석 CSV 파일을 읽어 리스트로 반환한다."""
    data = []

    with open(filename, "r", encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)

        for row in reader:
            data.append({
                "position": int(row["position"]),
                "conservation": float(row["conservation"]),
                "entropy": float(row["entropy"]),
                "non_gap_count": int(row["non_gap_count"]),
                "gap_count": int(row["gap_count"])
            })

    return data


def draw_conservation(data, output_folder):
    """위치별 보존성 그래프를 저장한다."""
    positions = []
    values = []

    for row in data:
        positions.append(row["position"])

        if row["non_gap_count"] >= 55:
            values.append(row["conservation"])
        else:
            values.append(float("nan"))

    plt.figure(figsize=(12, 5))
    plt.plot(positions, values)
    plt.xlim(1, 492)
    plt.xticks(list(range(50, 451, 50)) + [492])
    plt.ylim(0, 1.05)
    plt.xlabel("Alignment position")
    plt.ylabel("Conservation")
    plt.title("RbcL Sequence Conservation")
    plt.grid(True)
    plt.tight_layout()

    plt.savefig(
        os.path.join(output_folder, "rbcl_conservation.png"),
        dpi=300
    )
    plt.close()


def draw_entropy(data, output_folder):
    """위치별 Shannon entropy 그래프를 저장한다."""
    positions = []
    values = []

    for row in data:
        positions.append(row["position"])

        if row["non_gap_count"] >= 55:
            values.append(row["entropy"])
        else:
            values.append(float("nan"))

    plt.figure(figsize=(12, 5))
    plt.plot(positions, values)
    plt.xlim(1, 492)
    plt.xticks(list(range(50, 451, 50)) + [492])
    plt.xlabel("Alignment position")
    plt.ylabel("Shannon entropy (bits)")
    plt.title("RbcL Sequence Diversity")
    plt.grid(True)
    plt.tight_layout()

    plt.savefig(
        os.path.join(output_folder, "rbcl_entropy.png"),
        dpi=300
    )
    plt.close()


def draw_sequence_coverage(data, output_folder):
    """위치별 gap이 아닌 실제 아미노산의 수를 그래프로 나타낸다."""
    positions = []
    counts = []

    for row in data:
        positions.append(row["position"])
        counts.append(row["non_gap_count"])

    plt.figure(figsize=(12, 5))
    plt.plot(positions, counts)
    plt.xlim(1, 492)
    plt.xticks(list(range(50, 451, 50)) + [492])
    plt.xlabel("Alignment position")
    plt.ylabel("Number of sequences without gaps")
    plt.title("RbcL Alignment Coverage")
    plt.ylim(0, 62)
    plt.grid(True)
    plt.tight_layout()

    plt.savefig(
        os.path.join(output_folder, "rbcl_coverage.png"),
        dpi=300
    )
    plt.close()


def main():
    input_file = "data/processed/rbcl_conservation.csv"
    output_folder = "results"

    os.makedirs(output_folder, exist_ok=True)

    data = read_conservation_data(input_file)

    draw_conservation(data, output_folder)
    draw_entropy(data, output_folder)
    draw_sequence_coverage(data, output_folder)

    print("===== RbcL 시각화 완료 =====")
    print("분석 위치 수:", len(data))
    print("결과 저장 폴더:", output_folder)
    print("생성 파일:")
    print("- rbcl_conservation.png")
    print("- rbcl_entropy.png")
    print("- rbcl_coverage.png")


if __name__ == "__main__":
    main()
