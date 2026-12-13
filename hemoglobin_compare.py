# 헤모글로빈 서열 비교: 정상 헤모글로빈(HbA)과 변이형(HbS, HbC, HbE 등)의 베타 사슬 차이를 찾아 CSV와 막대그래프로 저장한다.
# 실행 전 준비: pip install biopython matplotlib
# 실행 방법: hemoglobin.fasta와 같은 폴더에서  python hemoglobin_compare.py

import csv                                  # CSV 파일을 쓰기 위한 표준 라이브러리
from Bio import SeqIO                       # FASTA 파일을 읽는 Biopython 도구
from Bio.Align import PairwiseAligner       # 두 서열을 정렬하는 Biopython 도구
import matplotlib                           # 그래프 라이브러리
matplotlib.use("Agg")                       # 창을 띄우지 않고 그림 파일로만 저장하도록 설정
import matplotlib.pyplot as plt             # 그래프를 그리는 함수 모음

FASTA_FILE = "hemoglobin.fasta"              # 입력 파일: 정상 HbA와 변이형 서열들이 들어 있는 파일
CSV_FILE = "hemoglobin_diff.csv"             # 출력 CSV 파일 이름
PNG_FILE = "hemoglobin_diff.png"             # 출력 그래프 파일 이름
REFERENCE_ID = "human_HbA_beta"              # 비교 기준: 정상 인간 헤모글로빈 베타 사슬의 FASTA ID

# ---------- 1) 입력: FASTA 읽기 ----------
seqs = {}                                    # {FASTA ID: 아미노산 서열} 형태로 담을 빈 사전
for rec in SeqIO.parse(FASTA_FILE, "fasta"):  # FASTA 파일의 서열을 하나씩 읽는다
    record_id = rec.id.split("|", 1)[0]     # ID 뒤에 붙은 출처 정보(| 뒤)는 제외한다
    seqs[record_id] = str(rec.seq).upper()  # 간단한 ID를 기준으로 서열을 저장한다

if REFERENCE_ID not in seqs:                 # 기준 서열이 FASTA 파일에 없으면
    raise SystemExit(                        # 오류 이유를 알리고 프로그램을 멈춘다
        f"기준 서열 {REFERENCE_ID}를 찾을 수 없습니다. "
        "FASTA 파일의 첫 번째 ID를 확인하세요."
    )

names = [name for name in seqs if name != REFERENCE_ID]  # 기준 서열을 제외한 비교 대상 ID 목록

if not names:                                # 기준 서열 외에 비교할 서열이 없으면
    raise SystemExit("비교할 변이형 서열이 FASTA 파일에 없습니다.")

# ---------- 2) 처리: 정상 HbA와 전역 정렬 ----------
aligner = PairwiseAligner()                  # 정렬기를 만든다
aligner.mode = "global"                      # 전역 정렬: 서열의 처음부터 끝까지 맞춘다
aligner.match_score = 1                      # 같은 아미노산이면 +1점
aligner.mismatch_score = -1                   # 다른 아미노산이면 -1점
aligner.open_gap_score = -2                   # 빈칸(gap)을 새로 열면 -2점
aligner.extend_gap_score = -2                 # 빈칸을 이어 가도 -2점

rows = []                                    # CSV에 쓸 차이 행들을 담을 목록
counts = {}                                  # {비교 대상 ID: 차이 개수}를 담을 사전

for name in names:                            # 비교 대상 서열을 하나씩 처리한다
    counts[name] = 0                          # 해당 서열의 차이 개수를 0으로 시작한다
    reference_seq = seqs[REFERENCE_ID]       # 정상 HbA 베타 사슬 서열
    other_seq = seqs[name]                   # 비교할 변이형 베타 사슬 서열

    alignment = aligner.align(reference_seq, other_seq)[0]  # 가장 점수가 높은 정렬 하나를 선택한다
    reference_aln = alignment[0]             # 정렬된 정상 HbA 서열 (빈칸은 "-"로 표시)
    other_aln = alignment[1]                 # 정렬된 비교 대상 서열

    pos = 0                                  # 정상 HbA 서열을 기준으로 한 아미노산 위치
    for ref_aa, other_aa in zip(reference_aln, other_aln):  # 정렬된 두 서열을 같은 위치끼리 비교한다
        if ref_aa != "-":                    # 정상 HbA 쪽에 실제 아미노산이 있으면
            pos += 1                         # 기준 서열 위치를 1 증가시킨다

        if ref_aa != other_aa:               # 두 서열의 아미노산이 다르면
            if ref_aa == "-":                # 정상 HbA에는 없고 비교 서열에 추가된 아미노산이면
                label = f"beta{pos}+"         # 추가된 위치를 beta 위치 뒤에 +로 표시한다
            else:                            # 아미노산이 치환되었거나 비교 서열에서 빠진 경우
                label = f"beta{pos}"          # 정상 HbA 기준 위치를 표시한다

            rows.append([name, label, ref_aa, other_aa])  # ID, 위치, 정상 아미노산, 비교 아미노산을 기록한다
            counts[name] += 1                # 차이 개수를 1 증가시킨다

# ---------- 3) 출력: CSV 저장 ----------
with open(CSV_FILE, "w", newline="", encoding="utf-8") as f:  # CSV 파일을 쓰기용으로 연다
    writer = csv.writer(f)                   # CSV 작성기를 만든다
    writer.writerow(["comparison_id", "position", "HbA", "variant"])  # CSV의 열 이름을 쓴다
    writer.writerows(rows)                   # 찾아낸 차이 행들을 모두 저장한다

# ---------- 4) 출력: 막대그래프 저장 ----------
plt.figure(figsize=(9, 5))                   # 그래프 크기를 정한다 (막대가 늘어나 가로를 넓힘)
bars = plt.bar(list(counts.keys()), list(counts.values()))  # 비교 대상별 아미노산 차이 개수로 막대를 그린다
plt.bar_label(bars)                          # 각 막대 위에 차이 개수를 표시한다
plt.xticks(rotation=30, ha="right")         # 이름이 길어 겹치지 않도록 x축 글자를 기울인다
plt.ylabel("Number of differences vs normal HbA beta chain")  # y축 이름
plt.title("Hemoglobin beta chain: differences from HbA")      # 그래프 제목
plt.savefig(PNG_FILE, dpi=150, bbox_inches="tight")           # 그래프를 PNG 파일로 저장한다
plt.close()                                  # 그래프를 닫아 메모리를 정리한다

# ---------- 5) 화면에 요약 출력 ----------
for row in rows:                             # 차이 행을 하나씩
    print(row)                               # 화면에 출력한다
print(counts)                                # 비교 대상별 차이 개수를 출력한다
