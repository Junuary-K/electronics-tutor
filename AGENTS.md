# AGENTS.md — 전자공학 시각화 튜터

이 저장소에서 작업하는 에이전트(Hermes 등)가 읽고 따라야 할 규칙입니다.

## 이 저장소가 무엇인가

김준형의 전자공학 학습용 정적 웹 도구 모음입니다.
서버·빌드·외부 라이브러리 없이 **HTML 파일 하나가 곧 도구 하나**입니다.

| 파일 | 과목 | 내용 |
|---|---|---|
| `mosfet.html` | 반도체소자 | n-MOSFET 컷오프/선형/포화, 출력·전달 특성, 채널 에너지(핀치오프), g_m·r_o |
| `pmos-cmos.html` | 반도체소자 | p-MOSFET 부호규약, CMOS 인버터 VTC, 스위칭 문턱 V_M |
| `mos-cap.html` | 반도체소자 | MOS 커패시터 축적/평탄/공핍/반전, C-V, 게이트-산화막 개략 |
| `schottky-band.html` | 반도체소자 | Schottky 밴드 다이어그램 (평형/역바이어스) |
| `three-phase.html` | 회로이론 | Y-Y·Y-Δ·Δ-Y·Δ-Δ, 평형/불평형, 4선식/3선식, 페이저도, 풀이 과정 |
| `transfer.html` | 회로망해석 | 전달함수 H(s) — RC·직렬 RLC 6종, 극점·영점, 보드선도(점근선), 스텝응답 |
| `phasor-match.html` | 회로망해석 | 페이저도·전력 삼각형·순시전력, 최대 전력 전달(켤레정합) |
| `circuit-editor.html` | 회로이론 | R·L·C 회로를 직접 그리고 테브난/노턴(교류 복소) 구하기 |
| `thevenin.html` | 회로이론 | 값 편집형 테브난/노턴 단계 확인 |
| `ohms-law.html` | 회로이론 | 옴의 법칙 V=IR, 직렬·병렬·분압·전력, 예제 4종 단계별 풀이 |
| `maxwell.html` | 전자기학·전자장 | 맥스웰 방정식 4종(적분·미분형)과 각 식의 수치 예시 |
| `convolution.html` | 신호및시스템 | 컨볼루션 뒤집기·이동·곱하기·적분, 해석해 대조 |
| `eigen.html` | 선형대수 | 2×2 고유값·고유벡터, 단위원→타원, 복소 고유값 |
| `gauss.html` | 전자장 | 가우스 법칙 — 점·선·평면·구 대칭, 풀이 과정 |
| `em-wave.html` | 전자장 | 평면파 수직입사 반사·투과 — Γ·τ, 순간 전계, 정재파·SWR, 전력 R+T=1 |
| `kmap.html` | 디지털공학 | 불대수 간소화 — 카르노맵, 주항, 최소 SOP/POS(무관항, NAND-NAND) |
| `pipeline.html` | 컴퓨터구조 | 5단 파이프라인 RAW 해저드, 스톨·포워딩, CPI |
| `ode.html` | 공학수학 | 1계 적분인자(공진), 2계 특성방정식·미정계수, RK4 대조 |
| `index.html` | — | **첫 화면 = 교과 로드맵** (1~4학년 교과 계보, 과목별 대단원·문제 유형, 진로 6분기). 원래 서버 `/srv/tutor/index.html`에서 가져온 파일이다(현재는 레포가 기준이며 서버에 그대로 반영해 둠). 상단 `도구 모음` 버튼이 `tools.html`로 연결된다 |
| `tools.html` | — | **도구 목록** (과목별 `<section>`). 맨 위에 로드맵 카드(→ `index.html`)가 있다. 새 도구는 해당 과목 섹션에 카드를 넣고, 새 과목이면 섹션과 상단 `<nav>` 칩(개수 포함)도 함께 추가한다 |

## 절대 규칙

1. **단일 파일 유지.** 각 도구는 `무언가.html` 하나로 완결된다. 외부 CDN, npm, 빌드 단계 금지. (예외: 로드맵 `index.html`만 수식 렌더링용 로컬 `katex/` 사본을 쓴다 — 아래 로드맵 절 참고.)
2. **검증 없이 "된다"고 말하지 않는다.** 아래 검증 스크립트를 실제로 돌리고 종료 코드를 확인한다.
3. **숫자는 독립 계산과 대조한다.** 같은 코드로 낸 값을 같은 코드로 확인하는 것은 검증이 아니다.
4. **기존 페이지를 깨지 않는다.** `tools.html`의 카드 링크가 모두 200으로 열려야 하고, `index.html`(로드맵)과 `tools.html`이 서로 연결돼 있어야 한다.
5. **개인정보·토큰을 커밋하지 않는다.** 이 저장소는 공개다.

## 검증 스크립트

```bash
python verify_mosfet.py        # n-MOSFET 4개 동작점, 경계 연속성, g_m/r_o 수치미분
python verify_pmos_cmos.py     # pMOS 3개 동작점, CMOS VTC 7점, V_M, 전류평형
python verify_mosc.py          # MOS-C 7항목
python verify_tyu91.py         # 교재 Schottky 예제 6개 값 + 불변식 5개
python verify_3phase.py        # 3상 4가지 결선 기준값
python verify_thevenin.py      # R_th를 세 경로(테스트전원/I_sc/단계축소)로 대조
python verify_ac_thevenin.py   # R·L·C 교류 테브난, 복소 정합
python verify_convolution.py   # 컨볼루션: 해석해 대조·교환법칙·δ 항등식·격자 수렴
python verify_eigen.py         # 특성다항식 잔차·‖Av−λv‖·Vieta·거듭제곱법·회전각
python verify_gauss.py         # 플럭스 직접 적분=Q/ε₀·껍질 상쇄·MC Q_enc·선·평면 대조
python verify_phasor_match.py  # 메시 2×2·Tellegen·시간영역 P/Q 적분·소자법칙·수치탐색 최대전력
python verify_transfer.py      # H(s) vs 임피던스·극점=eig(A)·RK4 vs 부분분수·Mp·BW=ω₀/Q·위상자
python verify_em_wave.py       # BC 2×2 해 vs Γ·τ·포인팅 시간적분 R+T=1·시간영역 SWR·상반성
python verify_digital.py       # QM·정확 최소커버 vs 3ⁿ 큐브·부분집합 전수탐색·SOP/POS 진리표
python verify_pipeline.py      # 손계산 8케이스 스케줄·구조 항등식·해저드 원장부
python verify_ohms_law.py      # MNA 노달 해석 vs 닫힌형·전력 삼경로·예제 4종 답
python verify_maxwell.py       # 맥스웰 4종 수치 대조·쌍극자 ∮B·dA=0·I_d=I_cond·빛의 속도
python verify_ode.py           # 닫힌형 vs RK4·특성근/특수해 잔차·교과서 감쇠 3케이스·공진
```

모두 표준 라이브러리만 사용하고, **종료 코드 0 = 통과**입니다.
도구를 수정하면 해당 검증 스크립트의 기대값도 함께 고치고, 왜 바뀌었는지 커밋 메시지에 남긴다.

## 화면을 고칠 때 지켜온 설계

- **"한 단계씩 보여주기"가 이 프로젝트의 핵심 요구다.** 결과만 보여주면 실패로 본다.
- 계산에 쓴 중간값을 화면에 그대로 노출한다(그래야 결과와 과정이 어긋나지 않는다).
- 물리적으로 불가능한 그림을 그리지 않는다. 축을 압축했으면 **압축했다고 표시**한다.
  (예: Schottky 역바이어스에서 밴드 굽힘이 Eg의 4.7배 → 세로축 압축 배지)
- 모델의 한계(1차 square-law, 종속전원 미지원 등)를 화면이나 README에 적는다.
- 한국어 UI. 단위(Ω, mH, µF, V)를 라벨에 명시한다.
- **모든 도구 페이지는 `<body>` 바로 뒤에 돌아가기 바**(`<!--tutor-nav-->` ~ `#tutor-nav`: `← 도구 목록`(tools.html) · `교과 로드맵`(index.html))와, `</head>` 앞의 `#tutor-nav-css` 스타일, `</body>` 앞의 터치 포커스 스크립트(`.fld` 박스 어디를 눌러도 입력칸 포커스)를 둔다. 새 도구를 만들 때는 기존 도구 페이지에서 이 세 조각을 그대로 복사한다.
- 글씨는 화면에서 11px 아래로 내리지 않는다(폰·아이패드에서 읽혀야 한다). 가로 넘침이 없어야 한다.

## 배포

`main` 브랜치에 커밋하면 GitHub Pages가 자동으로 다시 빌드한다(약 1분).
사이트: https://junuary-k.github.io/electronics-tutor/

```bash
git add -A
git commit -m "..."
git push
```

## 서버(`lab.junuaryclaw.page`, `/srv/tutor`) 동기화 — 푸시하면 자동으로

**규칙: 레포를 푸시한 직후에는 사용자가 따로 시키지 않아도 항상 `./deploy-server.sh`를 실행해 서버를 레포와 똑같이 맞춘다.** 서버가 레포보다 뒤처진 채로 두지 않는다. (2026-11-30 사용자 지시)

`deploy-server.sh`가 하는 일(순서대로, 하나라도 실패하면 서버를 건드리지 않고 중단):
1. `HEAD == origin/main`이고 작업 트리가 깨끗한지 확인 — 푸시하지 않은 작업은 서버에 올리지 않는다.
2. `verify_*.py` 전부 통과 확인.
3. 서버 전체를 `~/tutor-backup-<시각>.tar.gz`로 백업(최근 10개 유지).
4. 드라이런으로 변경 예정 목록 출력 → `sudo rsync`로 `*.html`과 `katex/`만 반영(소유권 root, 권한 664).
5. 서버 파일과 레포 파일 바이트 비교, 라이브 주소(`lab.junuaryclaw.page`)의 해시·HTTP 200 확인.

주의: 서버는 root 소유라 쓰기에 `sudo`를 쓴다. 서버에만 있는 파일(`demo-*.html`, `midcheck*`, `verify-output.html`, `demo_*.mp4`)은 지우지 않는다(`--delete` 없음). 서버의 `tools.html`은 레포 버전이라 예전 '검증·기록' 카드는 없다(파일은 남아 있음). 되돌리려면 `sudo tar xzf ~/tutor-backup-<시각>.tar.gz -C /srv`.

푸시 자체는 사용자의 승인을 받은 뒤에 한다(서버 동기화만 자동).

## 확인 방법 (배포 후)

```bash
curl -s -o /dev/null -w "%{http_code}\n" https://junuary-k.github.io/electronics-tutor/
```

각 페이지(`index.html`, `tools.html`, 각 도구)가 200인지 확인한다. 404면 Pages 빌드가 아직 안 끝났거나 파일명이 틀린 것이다.

## 로드맵(`index.html`) 구조와 알려진 주의점

- 로드맵은 `MODULES` 표(약 533행)로 단원마다 도구 링크를 연다. 링크는 **상대경로**(`mosfet.html` 등)라서 GitHub Pages와 서버 어디서든 같은 곳의 최신 도구가 열린다.
- `MODULES`는 18개 도구를 모두 등록하고 있다. 단원 연결(`m:` 키, 단원당 도구 1개): `em-wave` → 전자장 4·전송및전파 3, `phasor-match` → 회로이론 4, `transfer` → 회로망해석 4·신호및시스템 3, `kmap` → 디지털공학 1·2. **새 도구를 만들면 `tools.html` 카드와 함께 `MODULES` 등록과 맞는 단원의 `m:` 연결도 한다.**
- 로드맵은 수식(`$…$`, 약 180곳)을 그리려고 로컬 `katex/` 폴더(KaTeX 0.16.22, MIT, 약 600 KB, `katex/NOTICE.txt`에 출처)를 쓴다. CDN은 쓰지 않는다. 도구 페이지에는 쓰지 않는다. 폴더가 없어도 페이지는 동작하지만 수식이 LaTeX 원문으로 보인다.
