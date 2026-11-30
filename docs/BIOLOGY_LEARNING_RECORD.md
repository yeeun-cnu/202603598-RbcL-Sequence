# 생명과학 학습 기록: 육상식물 RbcL 단백질 서열의 보존성 분석

## 1. 생물학적 질문

육상식물의 Rubisco large subunit(RbcL) 단백질 서열은 서로 다른 식물 사이에서 어느 정도 보존되어 있으며, 아미노산 변이는 정렬된 위치에 따라 어떻게 달라지는가?

RbcL은 Rubisco의 대단위체를 구성하는 단백질이다. Rubisco는 광합성의 탄소 고정 과정에 관여한다. 여러 육상식물의 RbcL 단백질 서열을 정렬하고 위치별 아미노산 분포를 비교하면 공통적으로 유지되는 위치와 변이가 나타나는 위치를 탐색할 수 있다.

분석 전에는 광합성에 관여하는 단백질의 구성 요소인 RbcL에 여러 식물 사이에서 공통으로 유지되는 아미노산 위치가 존재할 것으로 예상했다. 동시에 모든 위치가 동일하지는 않을 것으로 예상했다.

## 2. 핵심 생물학·생명정보학 개념

### RbcL과 Rubisco

RbcL은 Rubisco의 large subunit을 구성하는 단백질이다. Rubisco는 광합성의 탄소 고정 과정에 관여한다. RbcL 단백질 서열의 비교는 식물 사이에서 해당 단백질의 아미노산 서열이 얼마나 보존되어 있는지 살펴보는 방법이다.

### 서열 정렬과 gap

서열 정렬(sequence alignment)은 서로 다른 단백질 서열의 대응 위치를 맞추어 공통점과 차이를 비교하는 과정이다. 서열 길이와 삽입·결실의 차이를 반영하기 위해 정렬 결과에는 gap 기호('-')가 들어갈 수 있다. Gap은 실제 아미노산이 아니라 정렬 과정에서 사용하는 표시다.

본 프로젝트에서는 두 서열을 비교하는 Needleman-Wunsch 전역 정렬 알고리즘을 구현하고, 이를 이용해 중심 서열과 나머지 서열을 정렬하는 Center-Star 방식의 다중서열정렬(Multiple Sequence Alignment, MSA)을 수행했다.

### 보존성과 Shannon entropy

정렬된 각 위치에서 gap을 제외한 아미노산의 빈도를 계산했다. 최빈 아미노산이 차지하는 비율을 보존성(conservation)으로 사용했다. 또한 각 위치의 아미노산 분포를 Shannon entropy로 계산해 다양성을 수치화했다. 일반적으로 entropy가 낮으면 특정 아미노산에 분포가 집중되어 있고, 높으면 여러 아미노산이 상대적으로 다양하게 나타난다.

## 3. 최종 분석 과정과 결과

| 단계 | 수행 내용 | 최종 파일에서 확인한 결과 |
|---|---|---|
| 원본 데이터 | 육상식물 RbcL 단백질 FASTA 및 메타데이터 확보 | FASTA 300개 레코드 |
| 데이터 정제 | partial 레코드 제외 | 분석 후보 201개, 제외 99개 |
| 정렬 입력 준비 | 길이 400 aa 미만 제외 | 정렬 입력 194개, 길이 기준 제외 7개 |
| Center-Star MSA | 직접 구현한 방식으로 다중서열정렬 | 194개, 정렬 길이 499열, gap 4,484개 |
| 원본 보존 검사 | 정렬 서열에서 gap 제거 후 입력과 비교 | 194/194개 일치 |
| 정렬 구조 검사 | 모든 정렬 서열 길이 비교 | 모두 499 aa로 동일 |
| MAFFT 비교 파일 | 별도로 제공된 MAFFT 정렬 결과 확인 | 194개, 정렬 길이 492열, gap 3,126개 |
| 보존성 분석 | Center-Star 정렬의 각 위치별 통계 계산 | 499개 정렬 위치 분석 |
| 시각화 | 보존성·entropy·coverage 그래프 생성 | 그래프 3개 확인 |

최종 데이터 파일은 `data/raw/rbcl_landplants_raw.fasta`, `data/processed/rbcl_cleaned.fasta`, `data/processed/rbcl_alignment_input.fasta`, `data/processed/rbcl_aligned.fasta`, `data/processed/rbcl_mafft_aligned.fasta`, `data/processed/rbcl_conservation.csv`이다. 그래프는 `results/rbcl_conservation.png`, `results/rbcl_entropy.png`, `results/rbcl_coverage.png`에 저장되어 있다.

### 보존성 분석의 수치 요약

Center-Star 정렬 결과를 대상으로 계산한 499개 위치 중 완전 보존 위치(보존성 1.0)는 387개, 보존성이 0.9 이상인 위치는 464개였다. 서로 다른 아미노산 종류가 2개 이상 관찰된 변이 위치는 112개였다. 이 수치는 gap을 제외한 아미노산을 기준으로 계산한 코드 출력에 해당한다.

## 4. 결과 해석

이번 분석에서는 선택된 194개 육상식물 RbcL 서열을 정렬했을 때, Center-Star 정렬에서 499개의 정렬 위치가 만들어졌다. 보존성 계산에서는 499개 위치 중 다수에서 최빈 아미노산이 높은 비율을 차지했다. 이는 분석에 포함된 서열 집합 안에서 RbcL의 여러 위치가 공통적으로 유지되는 양상을 보인다는 뜻이다.

다만 완전 보존 또는 높은 보존성으로 계산된 위치가 곧 특정 생물학적 기능을 직접 증명하는 것은 아니다. 기능적 의미를 판단하려면 단백질 구조, 알려진 기능 부위, 문헌 등 추가 근거가 필요하다.

Center-Star와 MAFFT 결과는 정렬 길이와 gap 수가 서로 달랐다. Center-Star 결과는 499열·4,484 gaps, MAFFT 파일은 492열·3,126 gaps였다. 두 결과의 차이는 정렬 방법과 설정에 따라 정렬 배치가 달라질 수 있음을 보여준다. Gap 수가 더 적다는 사실만으로 어느 정렬이 생물학적으로 더 정확하다고 단정할 수는 없다.

## 5. 한계 및 주의 사항

1. NCBI에 등록된 레코드 수는 서로 다른 종의 수와 같지 않으며, 특정 종이나 분류군의 자료가 중복되거나 편중될 수 있다.
2. partial 레코드와 400 aa 미만 서열을 제외한 기준은 이번 프로젝트의 데이터 처리 기준이다. 400 aa라는 기준이 모든 RbcL 단백질에 적용되는 보편적인 생물학적 기준이라는 뜻은 아니다.
3. Center-Star 방식은 모든 가능한 다중서열정렬 중 전역 최적 결과를 보장하지 않는다.
4. 이번 보존성 값은 정렬 결과와 gap 제외 방식에 영향을 받는다. 정렬이 달라지면 위치별 계산 결과도 달라질 수 있다.
5. 보존성 및 entropy만으로 단백질의 실제 구조, 효소 활성 또는 생물학적 기능을 확정할 수 없다.
6. MAFFT 비교 파일의 정렬 파라미터와 실행 환경은 제공된 최종 산출물만으로 확인되지 않으므로, 해당 설정을 임의로 기록하지 않는다.

## 6. 참고 자료 및 추가 학습 기록

- Campbell Biology 12판의 2단원 11소단원을 참고했다.
- NCBI Protein: https://www.ncbi.nlm.nih.gov/protein/
- NCBI Taxonomy: https://www.ncbi.nlm.nih.gov/taxonomy
- MAFFT 공식 사이트: https://mafft.cbrc.jp/alignment/software/
- Clustal Omega: https://www.ebi.ac.uk/Tools/msa/clustalo/

교재 참고 범위: Campbell Biology 12판, 2단원 11소단원.
