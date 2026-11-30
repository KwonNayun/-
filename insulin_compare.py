# 인슐린 서열 비교: 사람 인슐린과 다른 자리를 찾아 CSV와 막대그래프로 저장한다.
# 실행 전 준비: pip install biopython matplotlib
# 실행 방법: insulin.fasta와 같은 폴더에서  python insulin_compare.py

import csv                                  # CSV 파일을 쓰기 위한 표준 라이브러리
from Bio import SeqIO                       # FASTA 파일을 읽는 Biopython 도구
from Bio.Align import PairwiseAligner       # 두 서열을 정렬하는 Biopython 도구
import matplotlib                           # 그래프 라이브러리
matplotlib.use("Agg")                       # 창을 띄우지 않고 그림 파일로만 저장하도록 설정
import matplotlib.pyplot as plt             # 그래프를 그리는 함수 모음

FASTA_FILE = "insulin.fasta"                # 입력 파일 이름
CSV_FILE = "insulin_diff.csv"               # 출력 CSV 이름
PNG_FILE = "insulin_diff.png"               # 출력 그래프 이름
REFERENCE = "human"                         # 비교 기준이 되는 이름

# ---------- 1) 입력: FASTA 읽기 ----------
seqs = {}                                   # {(이름, 사슬): 서열} 형태로 담을 빈 사전
for rec in SeqIO.parse(FASTA_FILE, "fasta"):        # FASTA의 서열을 하나씩 꺼낸다
    name, chain = rec.id.rsplit("_", 1)             # ID "pig_B"를 이름 "pig"와 사슬 "B"로 나눈다
    name = name.lower()                             # 이름을 소문자로 통일한다 (Human → human)
    chain = chain.upper()                           # 사슬을 대문자로 통일한다 (a → A)
    seqs[(name, chain)] = str(rec.seq).upper()      # 서열을 대문자 문자열로 저장한다

if (REFERENCE, "A") not in seqs or (REFERENCE, "B") not in seqs:   # 기준 서열이 없으면
    raise SystemExit("human_A, human_B 서열이 FASTA에 있어야 합니다.")  # 이유를 알리고 멈춘다

# ---------- 2) 처리: 사람 서열과 전역 정렬 ----------
aligner = PairwiseAligner()                 # 정렬기를 만든다
aligner.mode = "global"                     # 전역 정렬: 서열의 처음부터 끝까지 맞춘다
aligner.match_score = 1                     # 같은 아미노산이면 +1점
aligner.mismatch_score = -1                 # 다른 아미노산이면 -1점
aligner.open_gap_score = -2                 # 빈칸(gap)을 새로 열면 -2점
aligner.extend_gap_score = -2               # 빈칸을 이어 가도 -2점 (빈칸보다 치환을 우선하게 함)

names = []                                  # 비교 대상 이름을 FASTA 순서대로 담을 목록
for (name, chain) in seqs:                  # 읽어 온 서열의 이름을 차례로 본다
    if name != REFERENCE and name not in names:     # 기준이 아니고 아직 없는 이름이면
        names.append(name)                          # 목록에 넣는다

rows = []                                   # CSV에 쓸 행들을 담을 목록
counts = {}                                 # {이름: 차이 개수}를 담을 사전
for name in names:                          # 비교 대상을 하나씩 처리한다
    counts[name] = 0                        # 차이 개수를 0으로 시작한다
    for chain in ["A", "B"]:                # A사슬, B사슬 순서로 비교한다
        if (name, chain) not in seqs:       # 그 사슬 서열이 없으면
            print(f"경고: {name}_{chain} 서열이 없어 건너뜁니다.")  # 알리고
            continue                        # 다음 사슬로 넘어간다
        human_seq = seqs[(REFERENCE, chain)]        # 사람의 같은 사슬 서열
        other_seq = seqs[(name, chain)]             # 비교 대상의 서열
        alignment = aligner.align(human_seq, other_seq)[0]  # 점수가 가장 높은 정렬 하나를 고른다
        human_aln = alignment[0]            # 정렬된 사람 서열 (빈칸은 "-"로 표시됨)
        other_aln = alignment[1]            # 정렬된 상대 서열
        pos = 0                             # 사람 서열 기준 자리 번호
        for h, o in zip(human_aln, other_aln):      # 같은 칸의 두 글자를 짝지어 본다
            if h != "-":                    # 사람 쪽이 빈칸이 아니면
                pos += 1                    # 자리 번호를 1 올린다
            if h != o:                      # 두 글자가 다르면 차이로 기록한다
                if h == "-":                # 사람에게 없는 추가된 아미노산이면
                    label = f"{chain}{pos}+"        # "B30+"처럼 표시한다
                else:                       # 치환이나 빠진 자리이면
                    label = f"{chain}{pos}"         # "B28"처럼 표시한다
                rows.append([name, label, h, o])    # 이름, 위치, 사람, 상대 아미노산을 한 행으로 담는다
                counts[name] += 1           # 차이 개수를 1 올린다

# ---------- 3) 출력: CSV 저장 ----------
with open(CSV_FILE, "w", newline="", encoding="utf-8") as f:   # CSV 파일을 쓰기용으로 연다
    writer = csv.writer(f)                  # CSV 작성기를 만든다
    writer.writerow(["name", "position", "human", "other"])    # 첫 줄에 열 이름을 쓴다
    writer.writerows(rows)                  # 차이 행들을 모두 쓴다

# ---------- 4) 출력: 막대그래프 저장 ----------
plt.figure(figsize=(7, 4))                  # 그림 크기를 정한다
bars = plt.bar(list(counts.keys()), list(counts.values()))     # 이름별 차이 개수로 막대를 그린다
plt.bar_label(bars)                         # 막대 위에 숫자를 적는다
plt.ylabel("Number of differences vs human insulin")           # y축 이름
plt.title("Insulin: differences from human (A + B chains)")    # 그래프 제목
plt.savefig(PNG_FILE, dpi=150, bbox_inches="tight")            # PNG 파일로 저장한다

# ---------- 5) 화면에 요약 출력 (손 확인용) ----------
for row in rows:                            # 차이 행을 하나씩
    print(row)                              # 화면에 보여 준다
print(counts)                               # 이름별 차이 개수를 보여 준다
