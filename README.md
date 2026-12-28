# bioai_drug_delivery
Computational bio-AI experiments toward drug delivery: LNP transfection prediction, protein design tool validation, with strict evaluation and logged result/ 약물 전달을 향한 바이오 AI 실험 기록: LNP 형질 주입 효율 예측, 단백질 설계 도구 검증 (엄격한 평가와 결과 기록)
# bioai_drug_delivery

약물 전달 쪽 바이오 AI를 공부하면서 해 보는 실험들을 모아 두는 저장소입니다. 아직 시작 단계라 결과보다 기록이 더 많을 겁니다.

## 지금 하려는 것

- **lnp_te/**: 지질 구조만 보고 LNP가 세포에 mRNA를 얼마나 잘 넣는지(형질주입 효율) 예측해 보기. 아직 시작 전입니다.
- **snake_venom/**: 뱀독 3-finger toxin을 중화하는 결합체 설계 논문을 컴퓨터 안에서 따라가 보기. 구조 이해까지 했고, 다음은 예측 도구로 구조를 맞춰 보는 단계입니다. (제 노트 기준)

CPP(세포 투과 펩타이드)와 단백질 나노케이지 설계도 후보로 보고 있지만 아직 손대지 않았습니다.

## 이 저장소에서 지키려는 것

성능이 잘 나왔다는 말만 믿지 않으려고 합니다. 그래서 무작위 분할 말고 scaffold 분할로도 돌려 보고, 아주 단순한 기준선보다 정말 나은지 비교하고, 라벨을 섞어서 성능이 0 근처로 떨어지는지로 데이터 누수도 확인할 계획입니다. 시드를 여러 번 돌려서 평균과 표준편차로 적고, 논문 코드는 먼저 그대로 재현해 본 다음에 제 코드를 믿으려고 합니다.
확인하지 못한 건 확인하지 못했다고 적고, 사실이라고 쓴 건 출처 링크를 붙이려고 합니다.

## 쓰는 데이터

- AGILE (LNP 형질주입 효율): [LANTERN](https://github.com/AsalMehradfar/LANTERN) 저장소, MIT 라이선스. 원래 데이터의 이용 조건은 아직 확인하지 못했습니다.
- iPhos (LNP): [LipoBART](https://github.com/Sanofi-Public/LipoBART) 저장소. 학술·비영리 전용이라 파일은 여기에 올리지 않고 링크만 둡니다.
- CPPsite 2.0: [CPPsite](https://github.com/raghavagps/CPPsite) 저장소, GPL-3.0. 아직 쓰지 않았습니다.

## 아직 모르는 것

- "연구마다, 또 분할 방식마다 LNP 예측 성능이 얼마나 달라지는지"를 보여 주는 것이 이미 나온 이야기인지 선행 연구를 안 찾아봤습니다. 새롭다고 말할 수 없습니다.
- iPhos의 어떤 열이 성분이고 어떤 열이 비율인지는 논문을 읽어 봐야 확실해집니다.
- GPU가 필요한 건 Colab에서 돌릴 거라서, 아직 이 저장소에 결과는 없습니다.

실험 기록은 `docs/EXPERIMENT_LOG.md`에 날짜별로 적겠습니다.

작성자: [nok-in-silico](https://github.com/nok-in-silico). 코드는 MIT 라이선스입니다.
