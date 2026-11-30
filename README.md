# 202603598-RbcL-Sequence

NCBI Protein 데이터베이스에서 육상식물(Embryophyta)의 RbcL 단백질 서열을 수집하고, 서열 품질 관리, 직접 구현한 서열 정렬 알고리즘, 아미노산 보존성 분석 및 시각화를 수행한 프로젝트입니다.

## 1. 프로젝트 개요

RbcL(Ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit)은 광합성의 탄소 고정 과정에 관여하는 효소 Rubisco의 대단위체입니다. 본 프로젝트에서는 NCBI Protein에서 확보한 육상식물 RbcL 단백질 서열을 대상으로 공통적으로 보존되는 아미노산 위치와 서열의 변이 양상을 분석했습니다.

분석 과정에서 Needleman-Wunsch 쌍별 정렬과 Center-Star 다중 서열 정렬(Multiple Sequence Alignment, MSA)을 Python으로 구현했습니다. 또한 MAFFT 정렬 결과를 별도로 확보해 Center-Star 결과와 기본적인 정렬 지표를 비교했습니다.

## 2. 연구 질문

- NCBI Protein에서 육상식물 RbcL 단백질 서열을 얼마나 확보할 수 있는가?
- 수집한 서열 중 분석에 적합한 서열은 얼마나 되는가?
- 여러 육상식물에서 공통적으로 보존되는 아미노산 위치는 어디인가?
- 아미노산 변이가 나타나는 위치와 그 정도는 어떠한가?
- 직접 구현한 Center-Star 정렬과 MAFFT 정렬 결과에는 어떤 차이가 있는가?

## 3. 분석 대상 및 데이터 출처

- 분석 대상: 육상식물(Embryophyta)의 RbcL 단백질 서열
- 데이터베이스: [NCBI Protein](https://www.ncbi.nlm.nih.gov/protein/)
- 검색 분류군: NCBI Taxonomy Embryophyta, taxonomy ID 3193
- 최초 수집 규모: 단백질 서열 레코드 300개
- 데이터 형식: FASTA, CSV

300개는 생물종 수가 아니라 수집한 단백질 서열 레코드 수입니다. 동일한 생물종에서 여러 레코드가 수집될 수 있으므로 레코드 수와 종의 수를 동일하게 해석하지 않습니다.

메타데이터에는 accession, 생물종, 레코드 설명, 서열 길이, partial 여부 및 분류학적 정보가 포함됩니다.

## 4. 데이터 처리 및 품질 관리

원본 데이터와 처리 결과를 구분하고, partial 서열 제외 및 길이 기준을 적용했습니다.

| 처리 단계 | 서열 수 | 설명 |
|---|---:|---|
| 최초 수집 | 300개 | 육상식물 RbcL 단백질 레코드 |
| 정제 후 분석 후보 | 201개 | 300개 중 99개 제외 |
| 최종 정렬 입력 | 194개 | 201개 중 400 aa 미만 7개 제외 |

- 원본 FASTA와 메타데이터 CSV를 별도로 보관합니다.
- 정제 단계에서 partial로 표시된 서열을 제외합니다.
- 정제된 서열 중 400 aa 미만인 서열은 다중 서열 정렬 입력에서 제외합니다.
- 정제 결과와 제외 사유는 `rbcl_cleaning_report.csv`에 기록합니다.

400 aa 기준은 이번 프로젝트에서 정렬 대상을 정하기 위해 사용한 운영상 기준이며, 모든 RbcL 연구에 적용되는 보편적인 판정 기준은 아닙니다.

## 5. 분석 방법 및 주요 결과

### 5.1. 데이터 수집과 전처리

`src/data_collection.py`에서 NCBI E-utilities를 이용해 서열과 메타데이터를 수집합니다. `src/sequence_check.py`와 `src/data_validation.py`는 원본 서열 및 FASTA·CSV 대응 관계를 검사합니다. `src/data_cleaning.py`, `src/cleaned_data_check.py`, `src/prepare_alignment.py`에서 분석 후보를 정제하고 정렬 입력 파일을 생성합니다.

### 5.2. Needleman-Wunsch 쌍별 정렬

`src/pairwise_alignment.py`에 Needleman-Wunsch 전역 정렬 알고리즘을 구현했습니다.

- 일치(match): +2
- 불일치(mismatch): -1
- Gap penalty: -2

이 점수 체계는 알고리즘 구현과 학습을 위한 단순 설정입니다. BLOSUM 등 단백질 치환 행렬을 사용한 분석과는 결과가 다를 수 있습니다.

### 5.3. Center-Star 다중 서열 정렬

`src/multiple_alignment.py`에서 쌍별 정렬 점수를 이용해 중심 서열을 선정하고, 나머지 서열을 중심 서열에 맞추는 Center-Star 방식을 구현했습니다.

| 검사 항목 | 결과 |
|---|---:|
| 정렬 입력 서열 | 194개 |
| 정렬 전 서열 길이 범위 | 467–492 aa |
| 정렬 결과 길이 | 499 columns |
| 전체 gap 수 | 4,484개 |
| Gap이 포함된 서열 | 194개 |
| Gap 제거 후 원본 서열 복원 | 194/194 일치 |
| 모든 정렬 서열의 길이 동일 | True |

Gap 제거 후 원본 서열이 복원된다는 것은 서열 문자가 손실되지 않았음을 확인하는 기본 검사입니다. 이것만으로 정렬 위치가 생물학적으로 최적임을 보장하지는 않습니다.

### 5.4. MAFFT 결과와 비교

`data/processed/rbcl_mafft_aligned.fasta`에 동일한 194개 서열의 MAFFT 정렬 결과를 보관했습니다.

| 검사 항목 | Center-Star | MAFFT |
|---|---:|---:|
| 서열 수 | 194 | 194 |
| 정렬 길이 | 499 columns | 492 columns |
| 전체 gap 수 | 4,484개 | 3,126개 |
| Gap 제거 후 원본 서열 복원 | 194/194 | 194/194 |
| 모든 정렬 서열의 길이 동일 | True | True |

두 결과의 정렬 길이와 gap 수에는 차이가 있습니다. Gap 수가 적다는 사실만으로 정렬이 더 정확하다고 판단할 수 없으며, 생물학적 타당성을 판단하려면 보존 영역 및 알려진 RbcL 특징 등을 추가로 검토해야 합니다. MAFFT 버전과 실행 옵션은 확인 가능한 기록이 없어 미확인으로 남겼습니다.

### 5.5. 아미노산 보존성 및 다양성 분석

`src/conservation_analysis.py`는 Center-Star 정렬 결과를 읽어 각 정렬 위치의 최빈 아미노산, 보존성, Shannon entropy, gap 수 등을 계산합니다. 보존성은 각 위치에서 gap을 제외한 아미노산 중 최빈 아미노산이 차지하는 비율로 계산합니다.

| 분석 항목 | 결과 |
|---|---:|
| 분석 서열 수 | 194개 |
| 분석 위치 수 | 499개 |
| 완전 보존 위치 | 387개 |
| 보존성 0.9 이상 위치 | 464개 |
| 서로 다른 아미노산이 2종 이상인 변이 위치 | 112개 |

각 위치의 non-gap 서열 수가 다를 수 있으므로, 보존성 수치와 함께 해당 위치에 실제 아미노산이 존재하는 서열 수(Coverage)를 고려해야 합니다.

### 5.6. 결과 시각화

`src/visualization.py`에서 보존성 분석 CSV를 읽어 다음 그래프 3개를 생성했습니다.

- `results/rbcl_conservation.png`: 정렬 위치별 아미노산 보존성
- `results/rbcl_entropy.png`: 정렬 위치별 Shannon entropy
- `results/rbcl_coverage.png`: 정렬 위치별 non-gap 서열 수

## 6. 프로젝트 구조

아래는 현재 GitHub 저장소의 구성과 최종 분석 ZIP에 포함된 주요 파일을 바탕으로 정리한 구조입니다.

```text
202603598-RbcL-Sequence/
├── data/
│   ├── raw/
│   │   ├── rbcl_landplants_raw.fasta
│   │   └── rbcl_raw.fasta                  # 이전 수집 데이터
│   ├── metadata/
│   │   ├── rbcl_landplants_metadata.csv
│   │   └── rbcl_metadata.csv               # 이전 수집 데이터
│   └── processed/
│       ├── rbcl_cleaned.fasta
│       ├── rbcl_cleaning_report.csv
│       ├── rbcl_alignment_input.fasta
│       ├── rbcl_aligned.fasta
│       ├── rbcl_mafft_aligned.fasta
│       └── rbcl_conservation.csv
├── docs/
│   ├── AI_USAGE_LOG.md
│   ├── BIOLOGY_LEARNING_RECORD.md
│   └── TESTING_AND_VALIDATION.md
├── results/
│   ├── rbcl_conservation.png
│   ├── rbcl_entropy.png
│   └── rbcl_coverage.png
├── src/
│   ├── data_collection.py
│   ├── sequence_check.py
│   ├── data_validation.py
│   ├── data_cleaning.py
│   ├── cleaned_data_check.py
│   ├── prepare_alignment.py
│   ├── pairwise_alignment.py
│   ├── multiple_alignment.py
│   ├── conservation_analysis.py
│   └── visualization.py
└── README.md
```

### 주요 폴더 및 파일

| 경로 | 역할 |
|---|---|
| `data/raw/` | NCBI에서 수집한 원본 단백질 서열 |
| `data/metadata/` | 원본 서열에 대응하는 메타데이터 |
| `data/processed/` | 정제·정렬·보존성 분석 중간 및 최종 데이터 |
| `src/` | 데이터 수집, 검사, 정제, 정렬, 분석 및 시각화 코드 |
| `docs/` | 생물학 학습 기록, AI 활용 기록, 테스트 및 검증 기록 |
| `results/` | 분석 결과 그래프 |

`rbcl_raw.fasta`와 `rbcl_metadata.csv`는 이전 수집 단계의 파일입니다. 최신 육상식물 분석 파이프라인의 주요 입력은 `rbcl_landplants_raw.fasta`와 `rbcl_landplants_metadata.csv`입니다.

## 7. 실행 순서

모든 명령은 프로젝트 최상위 폴더에서 실행합니다. NCBI에서 새로 수집하는 경우에는 인터넷 연결이 필요합니다.

```powershell
python src/data_collection.py
python src/sequence_check.py
python src/data_validation.py
python src/data_cleaning.py
python src/cleaned_data_check.py
python src/prepare_alignment.py
python src/multiple_alignment.py
python src/conservation_analysis.py
python src/visualization.py
```

- `pairwise_alignment.py`는 Needleman-Wunsch 함수를 구현한 파일이며, `multiple_alignment.py`에서 불러 사용합니다. 단독 실행은 정렬 알고리즘 예시를 확인할 때 선택적으로 수행하면 됩니다.
- 이미 수집·정제된 파일이 있다면 해당 파일을 다시 생성할 필요 없이 원하는 분석 단계부터 실행할 수 있습니다.
- 각 단계의 입력 파일이 해당 경로에 존재하는지 확인한 뒤 실행해야 합니다.

## 8. 현재 진행 상황

- [x] 연구 주제 및 분석 방향 설정
- [x] NCBI Protein에서 육상식물 RbcL 서열 300개 수집
- [x] 서열 품질 검사 및 partial 서열 제외
- [x] 300개 중 201개 분석 후보 정제
- [x] 400 aa 기준 적용 및 194개 정렬 입력 생성
- [x] Needleman-Wunsch 쌍별 정렬 알고리즘 구현
- [x] Center-Star 다중 서열 정렬 알고리즘 구현
- [x] 194개 서열의 Center-Star 정렬 및 기본 무결성 검사
- [x] MAFFT 정렬 결과 확보 및 기본 지표 비교
- [x] 위치별 보존성 및 Shannon entropy 계산
- [x] 보존성·엔트로피·Coverage 그래프 생성
- [x] 새 환경에서 전체 파이프라인 재실행 확인 (사용자 확인)
- [x] 학습 기록, AI 활용 기록, 테스트 및 검증 문서 작성

핵심 수집·정제·정렬·보존성 분석·시각화 과정은 완료했습니다. 분류군별 유사도 분석과 더 깊은 생물학적 해석은 현재 결과물에 포함된 분석 범위를 넘어서는 후속 확장 과제로 남겨두었습니다.

## 9. 해석상의 유의 사항 및 한계

1. Center-Star는 실용적인 다중 서열 정렬 방식이지만, 가능한 모든 정렬 중 전역 최적해를 보장하지 않습니다.
2. Needleman-Wunsch 구현에 사용한 match/mismatch/gap 점수는 단순 점수 체계이며, 단백질 진화적 치환을 충분히 반영하지 못할 수 있습니다.
3. MAFFT와 Center-Star의 gap 수 및 정렬 길이 차이만으로 어느 정렬이 생물학적으로 더 정확한지 결정할 수 없습니다.
4. 보존성은 gap을 제외한 아미노산을 기준으로 계산하므로, Coverage가 낮은 위치는 해석에 주의해야 합니다.
5. NCBI 데이터베이스의 서열은 특정 분류군이나 연구 대상에 편중될 수 있으며, 수집한 300개 레코드가 육상식물 전체의 다양성을 균등하게 대표한다고 볼 수 없습니다.
6. 400 aa 필터는 이번 프로젝트의 운영상 기준입니다.
7. MAFFT 버전과 실행 옵션은 확인할 수 없어 미확인으로 기록했습니다.

## 10. 실행 환경 및 참고 자료

확인된 작업 환경:

- 운영체제: Windows
- Python: 3.13.16
- Biopython: 1.88
- Matplotlib: 3.11.2
- MAFFT 버전 및 실행 옵션: 미확인

참고 데이터베이스 및 도구:

- [NCBI Protein](https://www.ncbi.nlm.nih.gov/protein/)
- [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy)
- [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/)
- [NCBI BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi)
- [MAFFT](https://mafft.cbrc.jp/alignment/server/)
- [Clustal Omega](https://www.ebi.ac.uk/Tools/msa/clustalo/)
