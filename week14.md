이번주에는 Claude Fable 5.2 에게 제가 정리해둔 insulin.fasta를 첨부하고,
"Biopython의 SeqIO로 insulin.fasta를 읽어줘. ID는 '이름_사슬' 형식이야. 
PairwiseAligner로 각 서열을 human의 같은 사슬과 전역 정렬하고, 다른 자리의 위치·사람 아미노산·상대 아미노산을 CSV로 저장해줘. 
이름별 차이 개수는 Matplotlib 막대그래프로 그려줘. 각 줄이 무슨 일을 하는지 주석도 달아줘." 
라는 프롬프트를 작성해 insulin_compare.py 파일을 제공 받았습니다.

그래서 터미널의 같은 폴더에 insulin.fasta과 insulin_compare.py를 함께 두고, 
터미널에 pwd와 ls를 활용해 두 파일을 올렸던 폴더가 맞는지 확인했습니다.
이후에 Biopython은 이전에 1.85버전으로 설치해뒀으므로 pip install matplotlib만 입력해 matplotlib을 설공적으로 설치했습니다.

(Biopython 1.88을 사용하지 못한 이유는 1.88버전의 경우 Python 3.10 이상이 필요한데 저는 현재 Python 3.9에서 사용하고 있었기에 Biopython 1.85버전을 사용했습니다.
1.88버전을 사용하는 것과 1.85버전을 사용하는 부분에 코드 실행 결과에 차이가 없다는 사실은 확인했습니다.)

matplotlib을 설치한 후에는 python insulin_compare.py을 입력하여 코드를 실행했고, 
이후 ls를 실행하니 insulin_diff.csv와 insulin_diff.png 파일이 생성되었습니다.

그래서 검증을 위해 각 아미노산 서열들을 나란히 적고 다른 자리를 직접 세는 손코딩 과정을 진행한 결과,
insulin_diff.csv에 적힌 코드 결과와 동일하다는 점을 확인했습니다.
