# p62(pS349)–KEAP1–NRF2 축의 AlphaFold3 기반 PPI 비교 분석

분자생물학 개별 연구 보고서(최희연, 202502383, 나노바이오공학과)의 **분석 코드, AlphaFold3 원본 결과, 그림**을 모아 둔 저장소입니다.

## 연구 내용 요약
KEAP1 Kelch 포켓에 대한 세 펩타이드(15-mer)의 결합 예측을 AlphaFold Server(AF3)로 비교했습니다.

| 조건 | 펩타이드 (UniProt 번호) | 서열 |
|---|---|---|
| NRF2 ETGE | NRF2 isoform 1 (Q16236-1) 73–87 | `QLQLDEETGEFLPIQ` |
| p62 WT | p62 (Q13501) 342–356 | `SSKEVDPSTGELQSL` |
| p62 pS349 | 위와 동일, 8번째 Ser(= S349)에 SEP(phosphoserine) 적용 | `SSKEVDP[SEP]TGELQSL` |

KEAP1은 전장(Q14145, 624 aa)을 입력했습니다(잔기 번호가 UniProt과 동일).
각 조건당 5개 모델(AlphaFold Server 1회 실행, 2026-12-21)을 분석했습니다.

## 폴더 구조
```
data/af3/{ETGE,p62WT,p62pS349}/   AlphaFold Server 원본 출력 (model_0~4.cif, summary_confidences, full_data, job_request)
scripts/analyze_af3.py            ipTM / 계면 최소 PAE / 산성기·인산기–Arg 거리 계산 + Fig.3 생성
scripts/plddt_peptide.py          펩타이드(체인 B) 평균 pLDDT 계산 (Table 1, Fig.4 수치)
scripts/pocket_figure.py          포켓 확대 그림 생성 (Fig.5, model_0, Kelch Cα 정렬)
scripts/af3_analysis_template.py  초기 템플릿(데모 모드 포함, 보고서 수치와 무관)
results/af3_summary.csv           분석 결과 표
results/peptide_plddt.csv         pLDDT 결과 표
figures/                          보고서에 사용한 그림 (Fig.1 3WDZ 캡처, Fig.2 AF3 구조, Fig.3 그래프, Fig.5 포켓 확대)
report/report.docx                제출한 보고서
```

## 재현 방법
```bash
pip install -r requirements.txt
python scripts/analyze_af3.py      # results/af3_summary.csv, figures/fig_results.png 생성
python scripts/plddt_peptide.py    # results/peptide_plddt.csv 생성
python scripts/pocket_figure.py    # figures/fig5_pocket_closeup.png 생성 (model_0 기준)
```

## 주요 결과
- 계면 ipTM: ETGE 0.910 / p62 WT 0.814±0.005 / p62 pS349 0.898±0.004
- 펩타이드 평균 pLDDT: ETGE 80.80±0.28 / WT 68.77±0.27 / pS349 75.48±0.21
- 인산기 산소–Arg 구아니디늄 N 최소 거리(Å): Arg415 2.34, Arg483 2.60 (WT의 Ser349 산소는 3.00, 5.07)

## 유의사항
- ipTM, pLDDT는 예측 신뢰도이며 결합 친화도가 아닙니다. 5개 모델은 같은 실행의 결과여서 독립 반복이 아닙니다.
- 거리는 AF3 예측 좌표 기준입니다. 실험 구조(PDB 3WDZ, 마우스 Keap1–phospho-p62, 2.6 Å)와의 RMSD 비교는 수행하지 않았습니다.
- RFdiffusion3 / ProteinMPNN / Boltz-2 는 본 연구에서 실행하지 않았고 보고서에서 향후 제안으로만 다뤘습니다.
- `data/af3/` 의 AlphaFold Server 출력은 AlphaFold Server 이용 약관(`terms_of_use.md`)을 따릅니다. 비상업적 학습·연구 목적으로만 사용하세요.
