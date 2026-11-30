
import csv
import os
import math
from collections import Counter

INPUT_PATH = os.path.join(
    "data", "processed", "rbcl_aligned.fasta"
)

OUTPUT_PATH = os.path.join(
    "data", "processed", "rbcl_conservation.csv"
)


def read_fasta(file_path):
    records = []
    header = ""
    sequence = ""

    with open(file_path, "r", encoding="utf-8") as file:
        for line in file:
            line = line.strip()

            if line.startswith(">"):
                if header:
                    records.append([header, sequence])

                header = line[1:]
                sequence = ""
            else:
                sequence += line

        if header:
            records.append([header, sequence])

    return records


def calculate_entropy(counts):
    total = sum(counts.values())

    if total == 0:
        return 0

    entropy = 0

    for count in counts.values():
        probability = count / total
        entropy -= probability * math.log2(probability)

    return entropy


def main():
    records = read_fasta(INPUT_PATH)

    if len(records) < 2:
        print("분석하려면 최소 2개의 서열이 필요합니다.")
        return

    lengths = [len(sequence) for header, sequence in records]

    if len(set(lengths)) != 1:
        print("정렬된 서열의 길이가 서로 다릅니다.")
        return

    alignment_length = lengths[0]

    results = []

    for position in range(alignment_length):

        amino_acids = [
            sequence[position]
            for header, sequence in records
        ]

        gap_count = amino_acids.count("-")

        non_gap = [
            aa for aa in amino_acids if aa != "-"
        ]

        counts = Counter(non_gap)

        if counts:
            max_count = max(counts.values())

            most_common = sorted(
                aa for aa, count in counts.items()
                if count == max_count
            )

            conservation = max_count / len(non_gap)

        else:
            max_count = 0
            most_common = []
            conservation = 0

        entropy = calculate_entropy(counts)

        results.append({
            "position": position + 1,
            "most_common_aa": "/".join(most_common),
            "most_common_count": max_count,
            "non_gap_count": len(non_gap),
            "gap_count": gap_count,
            "conservation": round(conservation, 4),
            "entropy": round(entropy, 4),
            "distinct_aa_count": len(counts)
        })

    fields = [
        "position",
        "most_common_aa",
        "most_common_count",
        "non_gap_count",
        "gap_count",
        "conservation",
        "entropy",
        "distinct_aa_count"
    ]

    with open(
        OUTPUT_PATH, "w",
        encoding="utf-8-sig",
        newline=""
    ) as file:

        writer = csv.DictWriter(
            file, fieldnames=fields
        )

        writer.writeheader()
        writer.writerows(results)

    conserved = 0
    highly_conserved = 0
    variable = 0

    for row in results:
        if row["conservation"] == 1:
            conserved += 1

        if row["conservation"] >= 0.9:
            highly_conserved += 1

        if row["distinct_aa_count"] >= 2:
            variable += 1

    print("===== RbcL 보존성 분석 결과 =====")
    print("분석 서열 수:", len(records))
    print("정렬 위치 수:", alignment_length)
    print("완전 보존 위치:", conserved)
    print("90% 이상 보존 위치:", highly_conserved)
    print("변이 위치:", variable)
    print("결과 저장:", OUTPUT_PATH)


if __name__ == "__main__":
    main()
