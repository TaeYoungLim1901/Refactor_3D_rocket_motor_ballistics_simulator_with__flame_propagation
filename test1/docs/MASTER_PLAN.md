# MASTER PLAN — 통합 SRM 시뮬레이터 (test1/ 대개편)

> **실행 지침**: 새 세션은 이 파일 + `test1/CLAUDE.md`만 읽고 임의 Phase를 실행할 수 있어야 한다.
> 각 Step 완료 시 아래 상태 체크리스트와 메모리(`srm-refactor-progress.md`)를 갱신한다.
> 1 Step = 1 커밋. "USER 게이트" 스텝은 사용자 GUI 확인 후 다음 진행. §8 공통 규칙은 binding.

## ▶ 상태: **전 Phase(0–8) 완료, USER 최종 인수 통과 (2026-07-13)** — v1.0.0

507 테스트, frozen selftest 12/12, `dist/RocketSim/RocketSim.exe` (v1.0.0, 사용자 아이콘).
게이트 피드백 전부 반영(아이콘 taskbar = frozen 창 아이콘이 한 번도 로드된 적 없던
entry-script `__file__` 결함이 진짜 원인 — a72e9b8; export 실시간+end hold; Play 실시간).

**포스트 릴리스 검증(사용자 지시: "공개 배포에 견딜 때까지")**: `tools/cross_engine_sweep.py`
(9형상 × 3D↔0d_ode 상시 교차검증 하니스) + `docs/validation_report.md`. 요지: 완전 해상 형상
(bates/conical/moon) **±0.8%**; 박핀 형상의 gap은 **sliver 모델의 의도된 차이**(3D 소각 처리 / 0D 완전
연소 — 두 엔진이 현실을 bracket, GUI Statistics에 sliver 질량 노출); dgrain +13.8%→+3.3%(0.5 mm)
**수렴 확인** = coherent breakthrough 해상도 요건(복셀 ≤ 최소 피처/5 권고). z_seed 스냅 결함(음수
t_hinge) 수정. 온보딩은 `docs/ARCHITECTURE.md`(모델 무관).

**게이트 3건을 한 번에 확인하면 끝난다** — `dist\RocketSim\RocketSim.exe` 실행 후:
1. **7.5** — 3D 런 1회. peak Pc가 이전보다 **약 13% 낮게** 나오는 게 정상(GUI 기본 Nakka 모터:
   8.02 → 6.94 MPa). 총역적·Delivered ISP는 거의 불변이어야 한다(이게 올바른 서명 — 아래 7.5 절).
2. **8.1** — 3D View 체크 → 3D 시뮬 → Play(이제 실시간) → **애니메이션 export (gif/mp4 둘 다;
   영상 길이 입력, 기본값 = 연소시간 = 실시간)**. VTK 인터랙터는 실제 디스플레이가 필요해
   selftest가 유일하게 못 덮는 부분.
3. **8.2** — 아이콘/Help▸About 버전(1.0.0)/README. 아이콘은 사용자 이미지로 교체 가능:
   `python tools/make_icon.py --from 이미지.png` 후 재빌드(Explorer 아이콘 캐시 주의 — README).

**게이트 후속 반영분**: export 1.45× 배속(=30fps×dt_macro, mp4가 "덜 탄 채 끝나는" 것처럼 보인 원인 —
실제로는 99.4% 완주) → 길이 입력 + φ 시간보간 + 25fps(GIF는 centisecond 지연이라 30fps 표현 불가 = 끊김
원인) 91ea1f5; **Play 버튼도 동일 결함** → wall-clock 실시간화 1e7cefd; 아이콘 `--from` + 런타임 창
아이콘(`data/icon.png`, spec 무변경 — 기존 data 매핑에 편승) bafc801.

**8.1 게이트에서 이미 결함 1건이 잡혔다**: 애니메이션 export가 exe에서 gif/mp4 둘 다 실패
(소스에선 정상). 원인은 imageio가 **import 시점에 자기 dist-info 메타데이터를 읽는데**
`collect_submodules`가 메타데이터를 안 모아 `PackageNotFoundError`가 났고, **그게
`ModuleNotFoundError`의 서브클래스**라 pyvista의 가드가 "pip install imageio"로 **오보**한 것.
→ `collect_all`(=`copy_metadata`)로 수정 + ffmpeg 바이너리 동봉. 4318c3a. 상세는 8.1 절.

**7.5 완료 — 3D↔0D 절대 편차의 원인 규명·수정 (물리 변경, 골든 3종 재생성).**
7.2 헤더가 "미해결 물리 과제"로 등재했던 **3D 7.94 vs 0d_ode 6.51 MPa (+22%) / 소형 −28%**의 정체는
**level-set 경계조건 결함**이었다. 후보 3종(끝면/OD쉘 vs 해석 Ab, 소형 Vc 점화기 과도, marching cubes)
중 첫 번째가 맞았고, 기전은 예상보다 훨씬 단순했다.

**근본 원인.** `levelset_step_band`는 격자 밖 한쪽 차분을 **0으로** 둔다. 그런데 `extrude_and_cap`이
$\phi=\min(\phi_{2D},\ \min(z, L-z))$ 이므로 **그레인의 양 끝면은 정확히 z=0 / z=L 평면 위에 놓인다**
(그 평면 전체가 $\phi=0$). $k=0$에서 $F\ge0$ Godunov 분기는
$g_z=\max(\max(d_{zm},0)^2,\ \min(d_{zp},0)^2)$인데 $d_{zm}=0$(범위 밖)이고 $d_{zp}>0$(앞이 고체)라
$\min(d_{zp},0)=0$ → $g_z=0$. 같은 평면의 이웃도 전부 $\phi=0$이라 $g_x=g_y=0$ → $|\nabla\phi|=0$ →
**끝면 노드가 영원히 안 움직인다.** 전선 위치 실측: 끝면은 웹 3 mm까지 완전 고착, 이후 항구적 −4 mm 지연.
**격자 내부의 코어 벽은 −0.013 mm로 정확히 추종** — 이 대조가 결함을 경계로 국소화했다.

**결과.** 그레인이 짧아지지 않아 코어 측면적 $2\pi(r_c+w)L_{\rm eff}$가 과대($w{=}19.3$ mm에서
$L_{\rm eff}=79$ mm, 해석해 61.4 mm). 해석적 BATES 대비 $A_b$ 오차가 $w{=}0$의 −0.4%에서 **+27%**로 발산,
**peak $A_b$ +15%**. 게다가 **복셀 크기에 대해 비단조** — `ceil(L/voxel)·voxel == L`이 우연히 성립하면
후방 끝면까지 고착되므로 **물리 답이 반올림 우연에 의존**했다(1.5/1.0/0.7 mm에서 +9.1/+16.3/+9.2%).

**수정.** 경계에서 ghost node **선형 외삽**($d_{zm}:=d_{zp}$) — 부호거리장이 가스 쪽으로 이어지는 정확한
값. 반경 경계 셀은 전부 inhibited($r\ge1.15R>$ OD)라 x/y에는 영향 없음. **`levelset.py` @njit 커널
불가침 원칙의 유일한 예외**(§8): 그 원칙은 커널이 *옳기 때문에* 존재했는데 경계에서는 옳지 않았다.
이것은 리팩토링이 아니라 측정된 결함 수정이다.

**실측 (수정 후).** 끝면 추종 오차 −4 mm → **−0.002 mm**. peak $A_b$ 오차 +15.1% → **+2.0%**.
3D peak Pc vs `0d_ode`(igniter=0, full_core로 가정 정렬): 기준 +9.1/+16.3/+9.2% → **+0.28/+0.70/+0.59%**,
소형 +15.0/+7.0/+15.2% → **+1.60/+1.11/+0.50%** (단조 수렴 회복).
**골든 편차**(legacy KNSB): peak Pc **−16.6/−16.3/−12.8%**, 총역적 **+0.73/+0.56/+0.65%**,
연소시간 −3.7/−3.7/−2.2%. **역적이 거의 안 움직이는 것이 올바른 서명** — $I_t=\langle c^*C_f/g_0\rangle\times$
(배출질량)이고 장전 추진제는 어차피 한 번 다 탄다. **틀렸던 건 연소의 시간 분포이지 총량이 아니었다.**
질량보존 3종: `mass_balance_ratio` 0.99998→0.99801, **`mass_consumed/m_prop` ~0.99→1.00034**,
Isp(소모/배출) 134.3/136.8 s → **135.2/135.6 s** — 자기무모순성이 오히려 개선.
`tests/test_endface_regression.py`가 고정(끝면 추종 / $A_b$ vs 해석 BATES / 커널 경계 |∇φ|).
잔여 3D↔0D 역적 gap −2.8%(0.7 mm)는 복셀 이산화 + sliver 제거(질량의 2%)이고 격자와 함께 수렴 — 결함 아님.

**7.4 게이트 (다중 그레인 점화 — 확인 결과 결함 없음).** "0% ignition이 그레인마다 개별 적용되는 것 같다"는
지적을 실측으로 반증: `partial` 모드에서 후방 그레인의 $A_b$는 **t=0.70 s까지 정확히 0**이고
(= 100 mm / v_flame 0.15 m/s = 0.667 s), 그 시점에 **자기 전방 끝면**에서 점화된다 — 화염이 도달하는
유일한 면이기 때문이다. 시드는 스택 전장 기준이 맞다(50%면 두 그레인의 **경계면**에 한 개의 링;
그레인마다 중앙에 링이 두 개 생기는 것이 결함 서명인데 그렇지 않음). 다만 **`full_core` 모드는
모든 그레인의 모든 면을 t=0에 점화하고 높이(%)를 완전히 무시**하므로 두 그레인이 동시에 동일하게 타며,
증상 서술과 정확히 일치 — 게이트 관측이 이 모드였을 가능성.

**알려진 사소한 결함(미수정, 별도 스텝 후보)**: `_ignition_time_from_dist_core`가 z_seed를 격자 노드로
스냅하는데, 후방 가스 슬리버 노드로 스냅되면 `t_hinge = (L − z_seed)/v_flame`이 **음수**가 된다
(100% 시드에서 −3 ms). 영향은 무시할 수준(해당 셀은 어차피 t=0 점화)이나 실재하는 결함.

(이전 헤더 — 5.5 이후 기록은 상태표와 아래 상세 참조)

**5.5 코딩 완료, GUI 확인 대기**: Edit 메뉴 Undo/Redo(`gui/undo.py` — 스냅샷+디바운스,
`to_motor_config(quiet=True)`로 무효 중간상태는 히스토리에서 제외, 로드는 히스토리 리셋),
Help 메뉴 Theory(기존 theory_panel을 다이얼로그로 이동 — **Theory 탭 제거**)+About(openMotor 크레딧),
File 메뉴 결과 export 2종(런 완주 시 활성화, reset 시 비활성): `fileio/csv_export.py`(SI 채널 테이블,
채널/그레인 셀렉터 — openMotor와 달리 **의도적으로 SI 고정**, "SI는 유리까지만") +
`fileio/eng.py`(RASP — openMotor engExporter 관례 그대로: 헤더 필드 순서/말미 0추력점/t=0 +0.01N/
';' 2줄/등급 경계는 상위 클래스로. 의도적 이탈 1건: **≤32점 실샘플 데시메이션**(first/peak/last 보존),
openMotor는 전샘플 기록). `.bsx`는 D6대로 드롭 가능 후속.
**1차 게이트**: 재시작·export·Theory 이동(승인·유지)은 통과. Undo는 "방금 친 수치만 되돌아감" →
**97a458b**: 스택은 정상, 원인은 모달 ComponentDialog 안에서 QLineEdit이 Ctrl+Z를 가로채는 것.
애플리케이션 eventFilter로 라우팅(범위: 메인창+ComponentDialog; GrainDialog/추진제 편집기/export
다이얼로그는 의도적 제외), Edit 메뉴 aboutToShow가 디바운스 flush. **5.5 게이트 통과.**

**6.1 게이트 통과** (오버레이·단일시험 특성화 사용자 확인; 다중시험은 선택 기능, 헤드리스 검증).
**6.2 코딩 완료, GUI 확인 대기**: `ext/twophase.py` — 평형 2상 유동(γ′ 혼합 열용량비, R′=(1−ψ)R ⇔
M′=M/(1−ψ), T₀·a/n 불변)과 σp(a′=a·e^{σp(Tg−Tref)})를 **추진제 탭 변환**으로 구현, 엔진 진입점 2곳
(`sim0d.run_0d`, `worker_config_from_motor`)에서만 호출. ψ=0·factor=1이면 **같은 객체 반환** → 골든 13종
비트 동일이 구조적(전체 스위트 확인). Propellant에 psi/cs/sigma_p/t_ref(기본 무효과, pre-6.2 파일 로드 OK),
RsimExtras.grain_temp(K; GUI는 Propellant 컴포넌트에 °C 입력, 변환은 어댑터 한 곳씩). 편집기 4필드 추가.
.ric export는 키를 쓰되(우리 재임포트 왕복) openMotor는 무시 → ψ/σp≠0이면 WARNING. Theory 6b절 추가.
**⚠ 이중 계상 주의(문서화)**: 내장 탭은 이미 혼합물 물성(openMotor의 KNSB M=39.9가 그 증거) — ψ는
가스상 (k,T₀,M) 탭 전용. 실측: 혼합 탭에 ψ=0.2/Cs=2000 → c* −9.57%(계획서 −5~−10% 밴드), ψ=0.44 →
−23.4%(이중 계상의 크기). 기본 모터 0d_qs: ψ=0.44 → peak −43%/It −24.5%; σp=0.0032·±40K →
peak +14.8%/−23.6%, It ±1.6% 이내(같은 질량 배출 — 올바른 서명). 테스트 463개.
**6.4a 완료 (판정: 가능)**: rocketcea 1.2.3이 **cp314 휠 제공** — 계획서의 실패 예상(py3.12 별도 venv)은
폐기, 본 venv에 설치·핀. KNSB 65/35 커스텀 카드(KNO3/sorbitol 문헌 생성열)로 Tc=1594.9K@5MPa(Nakka
~1600K 정합). **get_Tcomb은 Rankine 반환**. CEA 챔버 MW 35.4 vs openMotor 유효 M 39.9는 규약 차 —
6.4b는 가스상 γ/M + 응축분율 ψ를 추출해 **6.2의 ψ 기구로 연결**할 것(유효 M을 굽지 말 것).
상세 `docs/thermochem_feasibility.md`.
**6.3 코딩 완료, GUI 확인 대기**: `ext/hardware.py`(재료 4종 MatWeb/ASM 전형값 — 6061-T6 276MPa/2700 등,
MEOP=max(Pc)(1+margin), thin-wall t_min=MEOP·SF·r_i/σ_y, t/D>0.1 플래그, burst=σ_y·t/r, 튜브 질량만 —
폐쇄부/노즐 추정 안 함(라벨 명시), `size_case` 단일 판정 소스). GUI: **6번째 컴포넌트 "Hardware"**(재료/
벽두께/margin/SF/라이너/캐스팅튜브 — RsimExtras 저장·watch·undo), Statistics에 MEOP(+burst)/벽 판정/
튜브질량/추진제 질량분율 4행(wall=0이면 숨김), 런 종료 시 UNDERSIZED면 경고 다이얼로그(stats와 같은
size_case → 불일치 불가). **"Apply liner/tube to grain OD" 명시 버튼**(전 그레인 OD=보어−2(라이너+튜브),
원자적 — 하나라도 무효면 무변경). 테스트 473개.
**6.4b 코딩 완료, GUI 확인 대기**: `ext/thermochem.py` — KN 3종 레시피(KNO3+sorbitol/dextrose/sucrose,
CRC 생성열), `cea_points`(live rocketcea) + `data/thermochem/*.json` 9점(1–12 MPa, `tools/gen_thermochem.py`로
재생성) 오프라인 폴백, `points_for`가 자동 선택. **유효-M 규약**: CEA 원시 챔버 MW(35.4)를 탭에 넣으면
우리 frozen c* 식이 CEA 평형 c*를 수 % 과대평가 → (γ,T₀)는 CEA, M은 c*_ideal(γ,R_u/M,T₀)=c*_CEA를 푸는
유효값. **KNSB에서 M_eff=39.82 ≈ openMotor 39.9 — 규약의 외부 교차검증.** 생성 탭은 ψ=0 의미(2상 효과가
M_eff에 내재 — 6.2 ψ를 얹으면 이중 계상). 편집기 "Generate tabs from thermochem..." 버튼(사용자 추진제
전용): 레시피/압력범위/밴드 수 다이얼로그 → k/T₀/M 갱신, **각 밴드의 (a,n)은 중점을 덮던 기존 탭에서
승계**(계획 요구), 저장은 여전히 명시적. 테스트 481개(라이브 CEA ↔ 베이크 파일 일치, 유효-M 왕복,
KNSB=Nakka/openMotor 정합, 편집기 배선). Phase 6 코딩 전체 완료.
**6.1 상세 (완료 기록)**: `fileio/testdata.py`(구분자 스니핑 테이블 로더 + burn_window 5% 규약),
`ext/characterize.py`(Saint-Robert log-log LSQ, 단일시험 압력적분 — 엔진의 `cd·pc·at/(η·c*)` 체인의 역연산,
η_c* = (At∫Pc dt/m_p)/c*_ideal, 다중시험 r̄=W/t_b 점), Results 오버레이(점선; SI 저장 + 런마다 표시단위
재발행, reset에도 생존 — "Clear overlay"만 제거), Edit→Characterize propellant... 다이얼로그(단일/다중
피팅, "Write fit to library" = 새 사용자 추진제 생성 — 원본 불변, k/T0/M은 원본 탭 복사; "Apply η"는
cstar_eff 위젯 설정 = undoable). ext/는 엔진이 임포트하지 않음 → 골든 비트 동일(전체 스위트로 확인).
합성 왕복 테스트: Kn 폐합 생성 데이터에서 (a,n) 1e-9 재현(수치층) / 다이얼로그 자체 상수로 1% 재현(배선층).
테스트 448개.

**5.4 게이트 통과** (단위 전환·왕복·추진제 CRUD 사용자 확인).
**Start 재시작 회귀 수정됨**: 원인은 완주한 3D 런이 `_configured=True`를 남겨 Start가
재개 분기로 빠지는 것 — dirty를 찍지 않는 정당한 변경(단위 Preferences, 라이브러리에서
동명 추진제 데이터 수정) 뒤에는 Start가 소진된 솔버를 1스텝 밟고 끝났다(재현: 33→34샘플,
동일 sim, 축 라벨 단위 미갱신). 수정: ① `_on_step_done`의 finished 분기가 `_configured=False`
— 완주 후 Start는 dirty와 무관하게 무조건 재구성+재시작(pause는 finished가 아니므로
resume 유지). ② `reload_user_propellants`가 이름뿐 아니라 선택 추진제의 **데이터** 변경도
`_mark_modified()`. 회귀 테스트 3종(완주 후 무편집 Start = 새 런 / pause 후 Start = 같은 솔버
재개 / 동명 데이터 편집 = modified). 위젯 편집의 dirty 체인 자체는 온전했음(_watch 정상).
**② Step 5.5**: Undo/Redo + Theory/About + CSV/ENG export (하단 상세 참조).

**Phase 4 완료**, 5.1·5.2 게이트 통과(레이아웃 재작업 2회 — 단일 열 고정 + 폭 측정 기반 — 사용자 확인).
**5.3 코딩 완료, GUI 확인 대기**: 서브플롯별 채널 콤보(2×2 유지; 0D는 per-grain 포함 11채널),
타임 슬라이더(4플롯 커서선 + 0D 그레인 이미지 + 3D 재생 프레임 연동), 그레인 후퇴 이미지 패널
(web map imshow + 슬라이더 시점 전선 contour — contour level이 곧 regression 채널 값).
게이트 피드백 반영 2회: ①그래프 2×2 → **단일 대형 플롯 + 채널 콤보**(통과). ②라이브 축 흔들림 →
**확장 전용 축**(통과). ③그레인 후퇴 이미지는 소진 렌더링까지 갔으나 **사용자가 컷**: 0D 런이 즉시
끝나 애니메이션으로 안 읽히고, 형상 확인은 에디터 열의 단면 미리보기가 이미 담당 → 우측 컬럼 제거
(슬라이더의 커서선 + 3D 재생 연동은 유지). **5.3 게이트 종결.**
**사용자 요청 등록**: openMotor처럼 in/psi/lbf 단위 선택 → **Step 5.4**의 units.py/preferences에서 구현.

> **프로젝트 제1 목적 (사용자 재확인)**: openMotor를 베끼는 것이 아니라, openMotor 같은
> 공신력 있는 시뮬레이션을 참조하여 **이상적 조건 하의 현실을 가장 정확하게 묘사**하는 것.
> 패리티(`0d_qs`)는 검증 수단이고, 물리적 충실도(`0d_ode`/`3d`)가 목표다.

패리티 현황은 `docs/parity_report.md`. 요약: 해석 형상 6종은 반올림 오차, 맵 형상은 역적 ≤1.6% ·
연소시간 ≤1스텝이며 후반에는 **의도적으로 발산**한다(openMotor가 케이스 접선 구간의 연소면을 지운다).
`0d_ode`와 `3d`는 openMotor를 재현하지 **않는다** — 질량을 보존하므로 플래토가 1.5~2.7% 낮다(§5).
**`0d_qs`만이 openMotor의 $\rho_p\gg\rho_c$ 근사를 유지한다**(패리티 계약이므로 건드리지 말 것).

> **골든과 GUI는 서로 다른 추진제를 쓴다.** `tests/baseline_cases.py`는 `propellant=`를 넘기지 않아
> `SimulationState`의 기본값인 **KNSB (legacy)**로 돌고, GUI 기본 콤보는 Step 1.4 이후 **Nakka - KNSB**다.
> 같은 기준 BATES(+igniter, 1 mm)에서 총역적 **616.5 N·s(legacy)** vs **582.4 N·s(Nakka)** — 대부분 밀도
> 1841→1750. 골든 수치를 GUI 기대치로 인용하지 말 것.
> 또한 GUI 기본 점화는 partial(화염전파)이라 `ab[0] ≈ 1.3e-5 m²`로 사실상 0이다. Ab(0) 관련 변경은
> GUI 화면으로 확인되지 않는다 — `full_core` 점화나 테스트로 봐야 한다.

Phase 4를 손대기 전에 `docs/openmotor_notes.md` §3·§8을 읽을 것 — 특히
`burnout_web_thres = 2.54e-5`, 종료는 피크 추력의 0.1%, 첫 샘플 `force = 0`,
`mass` 채널의 한 스텝 지연, `FmmGrain.faceArea`의 savgol 평활.

현재 상태: 테스트 **386개 통과**, 3D 골든 3종(4.5에서 재생성) + openMotor 골든 10종.

## 상태 체크리스트

| Step | 내용 | 크기 | 게이트 | 상태 | 커밋 |
|---|---|---|---|---|---|
| 0.1 | MASTER_PLAN 커밋 + CLAUDE.md 갱신 | S | headless | ✅ | 685459c |
| 0.2 | pyyaml 설치 + requirements 핀 | S | headless | ✅ | f64d434 |
| 0.3 | 3D 골든 베이스라인 자동화 | M | headless | ✅ | 2fe58d4 |
| 0.4 | 복셀 캡 → 경고+동의 정책 (D11) | S | USER | ✅ 확인됨 | e24fd7d — 96 B/cell 실측 |
| 1.1 | propellant.py + 내장 라이브러리 | M | headless | ✅ | 8ad646f — Nakka 3종+legacy; MIT/RCS는 3.1로 이월 |
| 1.2 | 3D 스택 propellant 스레딩 (비트 동일) | M | headless | ✅ | f9907fa |
| **1.5** | **질량보존 결함 수정 (서브셀 재초기화)** | **L** | **USER** | ✅ 1.21→1.11 | 1b33192 |
| **1.6** | **체적 기반 m_gen** | **M** | **USER** | ✅ 1.11→0.983 | 9d9bf58 |
| **1.7** | **inhibited mask를 OD로 (동결 추진제 제거)** | **S** | **USER** | ✅ 역적 수렴 | d4939a3 |
| 1.3 | erosive_enabled 기본 OFF (물리 변경) | S | USER | ✅ 확인됨 | 2c71041 |
| 1.4 | GUI 최소 노출 (추진제 콤보 + erosive 체크) | S | USER | ✅ Phase 1 완료 | ac8834c |
| 2.1 | motor.py + alerts.py + fileio/rsim.py | M | headless | ✅ | cfbadd0 |
| 2.2 | fileio/ric.py (.ric 왕복) | M | headless | ✅ | cfbadd0 |
| 3.1 | openMotor 비교 하니스 + 골든 10종 + notes | L | headless | ✅ | |
| 3.2 | R_UNIVERSAL → 8314.462618 (물리 정정) | S | headless | ✅ | |
| 3.3 | **3D 초기 SDF 결함 수정**: exact zero-set seed + skfmm 재거리화 | M | **USER** | ✅ 확인됨 | 5b97147 |
| 4.1 | regression2d.py + EndBurner 파라미터 | L | headless | ✅ | |
| 4.2 | sim0d.py quasi-steady + CLI + BATES 패리티 | L | headless | ✅ | 78b73f5 |
| 4.3 | 맵 형상 패리티 + massFlux 체인 | M | headless | ✅ | 3a2df5c |
| 4.4 | 0D transient-ODE 변형 (보존형; QS 대비 −1.6/−2.7%) | M | USER(Phase말) | ✅ | |
| 4.5 | **3D 챔버 ODE 보존형화** (물리 변경, 골든 재생성) | S | USER | ✅ 확인됨 | |
| 5.1 | 문서 컨트롤러 + 메뉴바 + **.ric 실물 상호운용** | M | USER | ✅ 확인됨 | |
| 5.2 | 단일 창 전환 + run_0d 워커 경로 + 그레인 리스트 | L | USER | ✅ **← GUI 확인 대기** | |
| 5.3 | 채널 셀렉터 + 타임 슬라이더 (그레인 이미지는 게이트에서 컷) | M | USER | ✅ 확인됨 | |
| 5.4 | 추진제 편집기 + 단위 환경설정 (SI/imperial) | M | USER | ✅ 확인됨 | |
| 5.5 | Undo/Redo + Theory/About + CSV/ENG export (+.bsx 선택) | M | USER | ✅ 확인됨 | f8e0daa+97a458b |
| 6.1 | 실측 오버레이 + a/n·c*eff 특성화 | M | USER | ✅ 확인됨 | 9f19d23 |
| 6.2 | two-phase 손실 + σp 온도 민감도 | M | USER | ✅ 확인됨 | 42a683f |
| 6.3 | 케이스/하드웨어 모듈 | M | USER | ✅ 확인됨 (3D탭 채움 a57fe9b 포함) | 8d51e01 |
| 6.4a | RocketCEA 스파이크 (타임박스) | S | headless | ✅ **가능** — cp314 휠 존재, KNSB Tc 1595K 검증 | |
| 6.4b | 테이블 기반 열화학 | M | USER | ✅ 확인됨 (편집기 테이블 ab0bd61 포함) | fa18913 |
| 7.1 | ChamberModel+GrainState3D 추출 (비트 동일) | L | headless | ✅ 골든 비트동일 | |
| 7.2 | motor3d.py 다중 그레인 3D | L | USER | ✅ 확인됨 (0d 5% 기준 철회 — 헤더 참조) | 1efbe47 |
| 7.3 | quasi-1D g_inlet 체인 (erosive 시) | M | headless | ✅ OFF 비트동일 | |
| 7.4 | 다중 그레인 3D 시각화 | M | USER | ✅ 확인됨 (점화 지적은 실측 반증 — 헤더 참조) | 7552be5 |
| **7.5** | **level-set 경계조건 결함 수정** (끝면 고착 → 3D↔0D +17%→+1.4%; 골든 재생성) | **M** | **USER** | ✅ 확인됨 | bde7074 |
| 8.1 | PyInstaller onedir 빌드 (+`--selftest`) | L | USER | ✅ 확인됨 (export 3건 + Play 실시간 후속 반영) | 29f9cbc+4318c3a+91ea1f5+1e7cefd+d11a2c9 |
| 8.2 | 아이콘/버전/README/최종 스위프 | S | USER | ✅ **최종 인수 통과** (오리 아이콘 8535402; taskbar 원인 = entry-script `__file__` a72e9b8) | bafc801+2adb615 |

---

## 0. Context (왜 이 작업인가)

test1/은 3D level-set burnback + chamber ODE 기반 SRM Internal Ballistics (강내탄도학) 시뮬레이터다.
사용자 요구: openMotor(reilleya/openMotor, GPLv3)와의 결과 차이 원인 규명 및 수정, openMotor 전 기능 +
타 시뮬레이터 유용 기능을 포괄하는 **통합 시뮬레이터**로 확장. 3D 연산은 체크박스 on/off 옵션화,
0D 모드(quasi-steady + transient 토글)를 기본으로. UI는 openMotor식 단일 화면(메뉴바 + 좌측 블록 패널).
PyInstaller onedir로 exe 배포. 구현 중 openMotor를 직접(헤드리스) 구동해 배치 비교·검증.

### 사용자 확정 결정 (재론 금지)
1. 0D 기본 모드 = openMotor 동일 quasi-steady + transient chamber-ODE 토글 (둘 다).
2. Multi-grain (다중 그레인) 스택: **0D와 3D 모두** 지원 (이종 형상 혼합 가능).
3. 확장 기능 **4종 전부**: (a) 시험 데이터 오버레이 + a/n·c*eff 특성화, (b) Two-phase loss + σp 온도 민감도,
   (c) 케이스/하드웨어 설계, (d) 열화학 커플링(CEA/PEP — 테이블 기반, live CEA는 스파이크 성공 시).
4. 패키징: PyInstaller **onedir**, windowed exe.
5. **3D 복셀 캡 해제**: 하드 에러(400/축, 20M) 제거 → 예상 메모리 경고 + 사용자 동의 시 무제한 진행.

---

## 1. 차이 원인 분석 (openMotor 소스 검증 결과 — 물리 판단의 근거)

크기 순. openMotor는 `staging` 브랜치 소스에서 직접 확인함.

**① Propellant Data (추진제 물성) — 지배적 원인.**
- test1: ρ=1841 kg/m³, 단일 (a,n)=(5.13 mm/s/MPaⁿ, 0.32), T0=1600 K, γ=1.13, R=200, 전달 c*=870 m/s (η=0.976).
- openMotor "Nakka - KNSB": ρ=**1750** (−5.2%), **5구간 압력별 (a,n) 테이블**(Nakka 실측 fit),
  γ=1.1361, T0=1520 K, M=39.9 g/mol → 이상 c*≈885 m/s, **c* 효율 없음**.
- 예: Pc=2 MPa에서 r: test1 6.4 mm/s vs openMotor 7.7 mm/s (≈20% 차).
  $P_c \propto (\rho_p\, a\, c^*)^{1/(1-n)}$이므로 지수적으로 증폭 → 수십 % Pc/추력 차이의 주범.
- **판단**: Nakka 탭 데이터가 실측 fit이므로 채택. 단 ρ는 편집 가능 필드(실측 주입 권장). 기존 상수는
  "KNSB (legacy)" 프리셋으로 보존(회귀 기준 재현용).

**② Chamber Closure (연소실 폐합).** openMotor는 ODE가 아니라 매 스텝 대수식
$P_c = (K_n \rho_p a c^*)^{1/(1-n)}$ (자유 체적/과도 없음, explicit Euler dt=0.03 s, **직전 스텝 압력** 사용).
test1은 자유 체적 질량수지 ODE. **과도 구간(점화/테일오프)은 test1이 더 현실적** — 둘 다 제공(토글).

**③ Erosive Burning (침식 연소).** openMotor 없음. test1은 Lenoir–Robillard 항이 **항상 ON인데
계수 α=1e-5, β=1.0이 미보정 placeholder** (constants.py) → 근거 없는 체계적 +편차.
**판단: 기본 OFF** (KNSB용 L-R 계수 실측치: Insufficient Evidence). 플래그로 보존.

**④ 기하 이산화.** openMotor는 2.5D FMM 맵(mapDim=750 픽셀) × 길이 압출; test1은 3D voxel level-set(1 mm).
각각 양자화 오차 수 % 이내. 3D가 일반성(콘, 엔드캡, DXF 3D 효과) 우위 — 옵션으로 유지.

**⑤ 기타.** burnout 기준(openMotor: web≤0.254 mm, 추력<피크 0.1% 종료 vs test1: 미연분율 2% + blowdown),
점화(openMotor: 150 psi 시드 즉시 전면 점화 vs test1: 화염전파+이그나이터), 노즐 침식/슬래그(openMotor만 있음).

**수정 방향 요약**: 추진제 탭형 추상화 + openMotor 데이터 도입, 0D quasi-steady 모드로 직접 검증,
erosive 기본 OFF, motorlib 헤드리스 배치 비교 하니스 구축.

---

## 2. 고정 아키텍처 결정 (D1–D12)

| # | 결정 | 근거 |
|---|---|---|
| D1 | 0D 그레인 후퇴는 기존 `build_2d_cross_section_mask`+`sdf_from_mask_2d` 재사용한 2D EDT 맵(≈750px/직경) + BATES/EndBurner/Conical은 해석식 fast path | EDT=연속극한에서 FMM과 동일; 10개 형상+DXF 단일 경로; 목표 패리티 1–2% |
| D2 | 0D quasi-steady 루프는 motorlib 의미론 복제: explicit Euler, 직전 스텝 압력으로 후퇴, **압력은 `getPressureFromKn`의 자기무모순 탭 선택**, web burnout **2.54e-5 m**, 추력<피크 0.1% 종료. 세부 의미론은 `docs/openmotor_notes.md` §3에 전사 완료(Step 3.1) | 패리티는 공식이 아니라 이산화까지 같아야 달성 |
| D3 | 0D transient는 기존 ballistics ODE 적분 루틴 재사용, 스칼라 Ab(w), $V_{gas}=V_{ch}-\sum V_{solid,i}(w)$ | ODE 구현 단일화 |
| D4 | 3D multi-grain = **그레인별 독립 level-set 그리드 + 공유 ChamberModel** | 메모리 비례, 기존 불변식 보존, 단일 그레인 경로 비트 동일 유지 |
| D5 | GUI는 문서 주도(`gui/document.py`의 MotorConfig); undo/redo = 스냅샷 스택(cap 100) | 문서가 작은 dict라 스냅샷이 자명하게 정확 |
| D6 | undo/redo, .bsx, live-CEA는 각 Phase 마지막 배치, 개별 드롭 가능 | 리스크 격리 |
| D7 | 열화학은 **테이블 기반**(오프라인 CEA 생성 JSON); live RocketCEA는 py3.12 tools venv 스파이크 성공 시만 | RocketCEA는 Fortran 컴파일 필요, py3.14 휠 없음 |
| D8 | GPLv3 위생: openMotor 클론은 `tools/openmotor_compare/` (gitignored) 블랙박스 전용. 수식은 재구현, **데이터 값**(추진제 상수)만 사용. README에 크레딧 | 라이선스 독립성 |
| D9 | erosive 기본 OFF (0D는 애초 미탑재, 3D는 `erosive_enabled` 플래그) | §1-③ |
| D10 | 내부 전량 SI; `units.py`가 위젯/CSV 경계에서만 변환 (metric/imperial 환경설정) | .ric 및 기존 내부와 일치 |
| D11 | **복셀 캡 정책**: 하드 raise 제거. `geometry`는 예상 메모리(GB) 추정치를 반환, GUI는 소프트 임계(기본 20M voxel) 초과 시 동의 다이얼로그, 헤드리스는 경고 로그 + 파라미터로 무시 가능 | 사용자 확정 요구 #5 |
| D12 | UI 라벨은 영어 유지(openMotor 용어 1:1 대응) | 비교·문서화 용이. 요청 시 후속 한글화 |

---

## 3. 목표 모듈 구조

```
test1/src/rocket_sim/
├── constants.py        # 축소: 환경 상수만 (P_AMBIENT, G0, LR 기본값, 화염전파). 추진제 데이터 이탈
├── propellant.py       # NEW: Propellant/PropellantTab + 내장 라이브러리 (openMotor 20종 + KNSB legacy)
├── motor.py            # NEW: MotorConfig 문서 스키마(grains/nozzle/config/propellant + rsim 확장), validate()
├── regression2d.py     # NEW: GrainRegressionMap (2D EDT 맵: Ab/perimeter/faceArea/volume vs web) + 해석식 fast path
├── sim0d.py            # NEW: 0D 엔진 (quasi-steady + transient-ODE), multi-grain, 채널 기록, 종료 조건
├── alerts.py           # NEW: SimAlert(ERROR/WARNING) + 설계 검사 (port/throat, massFlux, maxP, 탭 범위)
├── units.py            # NEW: SI 내부 ↔ 표시 단위 변환 레지스트리
├── fileio/             # NEW: rsim.py(.rsim YAML 자체 포맷) / ric.py(.ric 왕복) / eng.py(RASP) /
│                       #      bsx.py(BurnSim) / csv_export.py / testdata.py(실측 CSV)
├── ext/                # NEW: characterize.py(a,n,c*eff 피팅) / twophase.py(2상+σp) /
│                       #      hardware.py(케이스/라이너) / thermochem.py(테이블 열화학)
├── ballistics.py       # Phase 7에서 ChamberModel+GrainState3D 추출 (공개 표면 비트 동일 유지)
├── motor3d.py          # NEW (Phase 7): MotorSim3D 다중 그레인 오케스트레이터
├── geometry.py         # 캡 정책 변경(D11)만; levelset.py 커널 동결, quasi1d.py는 g_inlet 파라미터만 추가
└── gui/
    ├── main_window.py      # 재작성: 단일 창 (메뉴바 + 좌 motor_panel + 우 결과 영역)
    ├── document.py         # NEW: MotorDocument (dirty, undo 스택, changed 시그널)
    ├── motor_panel.py      # NEW: 좌측 블록 — 추진제 콤보, 엔진 콤보[0D QS|0D ODE], "3D simulation" 체크박스,
    │                       #      그레인 테이블(+Nozzle/Config/3D설정/Hardware 행), Add/Edit/Del/Copy/Up/Down, Run
    ├── grain_forms.py      # NEW: param_panel에서 형상별 폼 추출 (mm 직경 관례 유지)
    ├── editor_dialogs.py   # NEW: Grain/Nozzle/Config/3D설정 편집 다이얼로그
    ├── propellant_editor.py# NEW: 추진제 관리자 (탭 테이블 + burn-rate 미리보기; 사용자 추진제는
    │                       #      %LOCALAPPDATA%/rocket_sim/propellants.yaml 영속)
    ├── preferences_dialog.py # NEW: 단위 환경설정 (QSettings)
    ├── grain_image_panel.py  # NEW: 그레인별 2D 후퇴 맵 이미지 (슬라이더 연동 contour)
    ├── plot_panel.py       # 확장: 채널 셀렉터, 타임 슬라이더, 실측 오버레이
    ├── stats_panel.py / viz_panel.py / animation.py / theory_panel.py  # 재사용 (viz는 3D 체크 시 lazy 생성)
    └── sim_worker.py       # 확장: run_0d 전체 실행 경로 추가 (기존 3D step 경로·payload 키 불변)

test1/tools/gen_3d_baseline.py            # 3D 골든 CSV 재생성 도구
test1/tools/openmotor_compare/            # 클론+venv-om(py3.12)+골든 생성 (gitignored 클론)
test1/tests/golden/                       # 커밋되는 골든 CSV (3D 기준 + openmotor/*.csv)
test1/docs/{MASTER_PLAN,openmotor_notes,parity_report}.md
test1/packaging/{rocket_sim.spec,build.ps1,rthook_env.py}
```

**레이어 규칙**: `propellant/motor/regression2d/sim0d/alerts/units/fileio/ext`는 gui·VTK·Qt를 절대 import하지 않는다
(0D 헤드리스 및 경량 패키징 보장). 3D 스택은 propellant/motor의 소비자.

---

## 4. 문서 스키마 (.rsim / .ric)

`.rsim` = YAML, `{version:[1,0], type:motor, data:{...}, rsim:{...}}`.
`data`는 openMotor `.ric` v0.6.2의 `data{config,grains,nozzle,propellant}`와 **동일 레이아웃**(SI, 직경 단위 m).
`.ric`의 `version`은 포맷 버전이 아니라 **앱 버전**(`uilib.fileIO.appVersion`)이다.
- config (openMotor `MotorConfig.props` 전 11개; Step 3.1에서 클론으로 확정):
  ambPressure 101325 / timestep 0.03 / **burnoutWebThres 0.001/39.37 = 2.54e-5** (0.001 inch — 종전 2.54e-4는 10배 오류) /
  burnoutThrustThres 0.1 [%] / mapDim 750 / maxPressure 1500·6895 = 10342500 /
  **maxMassFlux 2/0.001422 = 1406.4697609001405** / minPortThroat 2.0 /
  maxMachNumber 0.7 / sepPressureRatio 0.4 / flowSeparationWarnPercent 0.05.
  **igniterPressure는 없다** — openMotor가 0.4.0→0.5.0 마이그레이션에서 모터 config에서 삭제했다.
- nozzle: {throat, exit, throatLength, divAngle, convAngle, efficiency, erosionCoeff, slagCoeff}
- propellant: {name, density, tabs:[{minPressure,maxPressure,a,n,k,t,m}]}  # a: m/(s·Paⁿ), m: g/mol
- grains: [{type: "BATES"|..., properties:{diameter, coreDiameter, length, inhibitedEnds, ...}}]

`rsim` 확장 블록 (`.ric` export 시 드롭): engine(0d_qs|0d_ode|3d), losses{cd, cstarEff},
igniter{mass, burnTime}, erosive{enabled, alpha, beta}, chamber{vcExtra, grainGaps[]},
three_d{voxelSize, dtMacro, maxTime, ignitionMode, ignitionHeightPct, vFlame},
propellantExtra{particleFraction, cs, sigmaP, tRef}, hardware{...}, testdata{...}.

`.ric` 매핑: 형상 키 ↔ openMotor 타입 문자열(bates→BATES, moon→Moon Burner, rodtube→Rod and Tube,
dxf→Custom Grain(폴리곤 export) 등), 반경→직경 변환, 미지 키는 `_ric_raw` passthrough로 무손실 왕복.
대응 불가 항목은 **경고 목록으로 명시** (무단 드롭 금지). 정확한 속성명은 Phase 3에서 클론 소스로 확정.

**핵심 클래스** (`propellant.py` / `motor.py`) — Step 1.1 구현 확정 사항:
- `c_star_ideal(gamma, r_gas, t0)`가 `ballistics.py`에서 **propellant.py로 이동**(ballistics는 재수출).
  openMotor의 역수 형태와 대수적으로 동일함을 테스트로 확인.
  ~~`R_UNIVERSAL=8314.0` (openMotor의 절단값)~~ → **틀렸다.** 핀 클론의 `motorlib/constants.py`는
  `gasConstant = 8314.462618` (CODATA)다. Step 3.2에서 정정 (`docs/openmotor_notes.md` §1).
- `PropellantTab(min_pressure, max_pressure, a, n, k, t, m)` → 파생 `r_gas=8314/m`, `c_star_ideal`,
  `burn_rate(p)` (ndarray 지원, 음압 클램프), `contains(p)` (openMotor의 **엄격 부등호**).
- `Propellant(name, density, tabs)`; `get_tab(p)` = 포함 탭 또는 **최근접 탭 fallback**(경계 동점은 하위 탭),
  `in_range(p)` (False면 외삽 경고 대상), `burn_rate(p)`.
  σp/particle_fraction 등 확장 필드는 `.rsim`의 `propellantExtra` 블록으로 분리되므로 **Phase 6.2에서 추가**
  (1.1에 선행 도입하지 않음 — 미사용 필드 배제).
- 내장 4종: **Nakka - KNSB**(ρ=1750, 5탭, 기본값), Nakka - KNDX(ρ=1785, 5탭), Nakka - KNSU(단일 탭),
  **KNSB (legacy)**: 단일 탭 ρ=1841, a_SI=burn_rate_coefficient_si(5.13, 0.32), n=0.32, k=1.13, t=1600,
  m=8314/200=41.57 (IEEE-754 정확 왕복 확인) → legacy c*_ideal = **891.440 m/s** (이전 문서의 891.2/891.24는 부정확).
- **MIT/RCS 16종은 Phase 3.1로 이월**: 두 차례의 독립 웹 조사가 밀도·T0에서 불일치(예: Cherry Limeade
  1670 vs 1680 kg/m³, T0 2800 vs 3500 K). 핀 고정 클론의 `uilib/defaults.py`를 디스크에서 직접 읽어 전사할 것.

Nakka - KNSB 5탭 (SI; k=1.1361, t=1520, m=39.9 공통):

| minP (Pa) | maxP (Pa) | a | n |
|---|---|---|---|
| 103425 | 806715 | 1.9253259619746373e-06 | 0.625 |
| 806715 | 1503110 | 0.6656608561590813 | -0.313 |
| 1503110 | 3792250 | 0.009528121181782798 | -0.0145 |
| 3792250 | 7032900 | 2.709667768835332e-06 | 0.5245 |
| 7032900 | 10673460 | 0.00417677261069904 | 0.059 |

---

## 5. 단계별 계획 (Phase 0–8)

**공통 검증** (PowerShell 5.1, `&&` 금지):
`$env:PYTHONPATH='d:\vibecoding\test1\src'; d:\vibecoding\test1\venv\Scripts\python.exe -m pytest d:\vibecoding\test1\tests\ -q`
— 기존 **55개** 테스트 전 스텝 그린 유지. 1 Step = 1 커밋(파일 명시 스테이징), 커밋 메시지 말미에 측정 편차 기재.
"USER 게이트" 표기 스텝은 사용자 GUI 확인 후 다음 진행.

### Phase 0 — 기반 작업
- **0.1 (S)** 이 문서를 `test1/docs/MASTER_PLAN.md`로 커밋(+상태 체크리스트 헤더), `test1/CLAUDE.md` 갱신
  (Python **3.14.6** 명기 — 3.13 아님, PyYAML/PyInstaller 미설치 사실, 플랜 포인터), 메모리 갱신. Gate: headless.
- **0.2 (S)** `pyyaml` 설치 + `test1/requirements.txt` 핀. 검증: import. Gate: headless.
- **0.3 (M)** **3D 골든 베이스라인 자동화**: `tools/gen_3d_baseline.py` (GUI 기본 BATES, igniter 0 g / 3 g 두 변형,
  erosive 현행 ON) → `tests/golden/baseline_3d_bates*.csv` (t,pc,thrust,ab,vc,m_gen,m_out 전체 정밀도) +
  `tests/test_3d_regression.py` (rtol=1e-12). 수동 motor_data.csv 프로토콜 대체. 실행 >120 s면 절단 골든+
  거친 복셀 완주 케이스 병행(측정 후 결정, 테스트 docstring에 기록). Gate: headless.
- **0.4 (S)** **복셀 캡 정책 전환 (D11, 사용자 요구)** — 완료. `make_grid_isotropic`의 하드 raise 제거 →
  `RuntimeWarning`(`warn_over_soft_limit=False`로 억제 가능). `estimate_grid_cost(outer_radius, length,
  voxel_size, frame_count=0)` → `GridCost(dims, cells, solver_bytes, frame_bytes, total_gb, over_soft_limit)`.
  상수는 **실측**: `BYTES_PER_CELL_SOLVER=96` (전연소 peak working set − 150 MB 프로세스 베이스라인;
  1.2/0.9/0.75 mm에서 84.9/88.7/89.6 B/cell), `BYTES_PER_CELL_FRAME=4` (GUI float32 재생 캐시).
  `MAX_*` → `WARN_VOXELS_PER_AXIS`/`WARN_TOTAL_VOXELS`(400 / 20M, 소프트).
  GUI: `ParamPanel.grid_cost()` → readout("-- large, up to ~X GB")과 `MainWindow._confirm_grid_cost`
  Yes/No 다이얼로그(초과 시에만). 편차: 없음(기본 그리드 동작 동일, 상한만 개방; 골든 비트 동일).
  **Gate: USER** (대형 그리드 다이얼로그 확인).

### Phase 1 — 추진제 모델
- **1.1 (M)** ✅ `propellant.py` + 내장 4종 + `tests/test_propellant.py` 14개
  (legacy 탭이 `burn_rate_m_per_s`와 1e-12 일치, c*_ideal=891.440, 탭 경계 하위탭 승, 범위 밖 최근접 fallback,
  n<0 탭 sanity, openMotor 역수형 c* 대수 동등성). Gate: headless.
- **1.2 (M)** ✅ 3D 스택에 `propellant=` 스레딩 (`SimulationState`/`run_simulation`; 레거시 kwargs 우선 유지,
  매크로 스텝마다 현재 pc로 탭 갱신). 부수: `burn_rate.saint_robert_si`가 SI 법칙 단일 정의,
  `quasi1d`/`pressure_quasi_steady`/`integrate_ballistics_step`가 SI `a_si` 사용. 골든 비트 동일. Gate: headless.

- **1.5 (L, 완료 — 1.2 조사 중 발견)** **질량보존 결함: `reinitialize`의 부호-마스크 EDT.**
  **근본 원인.** 옛 `reinitialize`는 φ의 *부호 마스크*에 EDT를 걸었다. 이 방식은 등위면이 셀 내부 어디에 있는지
  알 수 없으므로, 남은 추진제가 아무리 얇아도 gas에 인접한 solid 셀에 +dx를 부여한다 → 매 호출마다 등위면을
  셀 경계로 밀어내며 **그레인을 다시 키운다**. 잡음이 아니라 **편향**이고, 격자를 조밀하게 할수록 악화됐다
  (이것이 "해상도를 높이면 나빠지는" 이상 현상의 정체). 일정 속도 F로 1 s 후퇴시키는 통제 실험:
  코어 반경이 20.000 mm여야 하는데 **15.886 mm(1.0 mm 복셀) / 12.750 mm(0.5 mm)**.
  (`advance_levelset` docstring이 "매 스텝 재초기화하면 전선이 얼어붙는다"고 기록한 것도 같은 원인이었다.)
  **marching cubes는 무죄**: 해석적 SDF에서 Ab 오차 −0.2%.
  **수정.** `reinitialize` → `skfmm.distance` (fast marching, 선형보간으로 서브셀 계면 위치를 시드).
  narrow-band(gamma+2셀)로 계산하고 원거리는 부호를 유지한 상수로 채움 — 밴드 내 값은 full FMM과 1e-17 일치,
  0.5 mm에서는 기존 EDT보다 오히려 빠름. scikit-fmm 2025.6.23은 **py3.14에서 빌드됨** (Phase 3/4 리스크도 해소).
  진단 `SimulationState.mass_balance_ratio` 신설 (기존 burnout 계산 재사용, 추가 비용 0).
  **실측 결과.** 격리된 레벨셋(코너 없는 코어, 일정 속도, 완전 연소): **1.375 → 1.025**. 기준 BATES: **1.211 → 1.113**.
  전선은 명령 반경에 −0.06% 이내 도달. 골든 편차: peak Pc **+0.4~0.5%**, peak F **+0.4~0.5%**,
  총역적 **−7.8~−7.9%**, 연소시간 **−4.6%** (2.397→2.286 s, 68→64스텝). 골든 재생성함.
  부수: `test_ignition_startup`의 5 s 상한 → 8 s (dgrain은 실제로 5.35 s에 완주; 상한이 짧아진 것).

- **1.6 (M, 완료)** **체적 기반 $\dot m_{gen}$.**
  **원인.** $\dot m_{gen} = \rho_p \int P_b(z) r(z)\,dz$ (Ab 적분)은 연속 극한에서만 coarea 공식과 일치한다.
  marching cubes가 재는 것은 **이산 등위면**의 면적이고, 이는 전선이 실제로 쓸고 지나가는 매끈한 면보다 거칠다
  → BATES에서 +11%, D-grain에서 +22% 과다. 1.5의 잔차 정체.
  **수정.** $\dot m_{gen} = \rho_p\,(V_{solid}(t) - V_{solid}(t+\Delta t) - V_{sliver})/\Delta t$.
  복셀 카운트는 서브셀 이동(매크로 스텝당 통상 0.5 cell)을 못 보므로 `geometry.smooth_solid_volume`
  (C¹ 평활 Heaviside, ε = 1·dx; 해석적 원통 체적을 0.01% 오차로 측정)로 적분. 체적은 스텝 간 캐시(추가 비용 1회/스텝).
  슬리버 제거분은 제외(연소가 아니라 기하학적 삭제). Ab는 **Kn/erosive quasi-1D용으로 계속 측정**, 질량수지에는 미사용.
  **결과.** 6개 형상 전부 `mass_balance_ratio` ∈ [0.983, 1.010] (D-grain은 1.22였음).
  `Isp_actual` 135.0 s가 모델 자신의 c*·Cf 체인이 함의하는 134 s와 일치(이전 155 s는 물리적으로 불가능).
  Pc 평탄 구간 거칠기 0.52% — 우려했던 차분 잡음은 결합 ODE에서 나타나지 않음.
  **골든 편차**(1.5 대비): peak Pc **−2.9/−3.1%**, peak F **−3.0/−3.2%**, 총역적 **−15.2/−15.0%**,
  연소시간 **+2.4/+2.2%**. 주의: 잉여 질량은 시간에 균일하지 않고 **상승 구간에 집중**되어 있었으므로
  peak Pc는 거의 안 움직이고 역적만 크게 떨어진다(코딩 전 예측 −8~−11%는 빗나감; 실측이 우선).
  부수: `test_ignition_startup`의 peak Pc 임계 3.0 → 2.0 MPa (dgrain 실제 피크 2.66 MPa; 이 테스트는
  "점화되는가"를 보는 것이지 압력 회귀가 아님).
  **금지**: m_gen을 상수로 스케일링해 맞추는 것.

- **1.7 (S, 완료 — 1.6 확인 중 발견)** **`compute_inhibited_mask`가 케이스가 아니라 추진제를 얼리고 있었다.**
  `r >= outer_radius - 2*max(dx)`를 동결 → OD 안쪽 2셀 두께의 그레인이 영원히 미연소.
  1.0 mm에서 웹의 **14.5%**, 1.4 mm에서 **20%**. 따라서 **총역적이 격자를 조밀하게 할수록 증가**(1.4→0.5 mm에서
  481→577 N·s)했고 수렴하지 않았다. GUI의 Delivered ISP(= 역적/**장전** 질량)는 KNSB인데도 약 116 s.
  φ는 코어 바깥 전체가 solid(케이스)이므로 **`r >= outer_radius`**를 동결하면 전선이 추진제 표면에서 정확히 멈춘다
  (동결 영역은 격자의 15% 반경 여유 덕에 여전히 여러 셀 두께).
  **결과**: 소모/장전 = 85.3% → **99.2%**, 총역적 601~626 N·s로 **±2% 수렴**, Delivered ISP **135.5 s**.
  질량수지는 6형상 0.984~1.022 유지. 편차(1.6 대비, 1 mm): peak Pc **+8.5%**, peak F **+8.9%**,
  총역적 **+17.2%**, 연소시간 **+7.0%** (코딩 전 예측 +8.4/+17.1/+7.4%와 일치).
  **⚠ 오차 상쇄 주의**: 유령 Ab 질량(+22%)과 동결 추진제(−15%)가 서로 가려주고 있었다. 하나만 고치면 결과가
  오히려 나빠 보인다. 셋 중 하나라도 손대면 `mass_balance_ratio`, `mass_consumed/m_prop`(>0.95),
  Isp vs `c*·Cf/g0`를 **함께** 재확인할 것.
- **1.3 (S, 완료, 물리 변경)** `erosive_enabled=False` 기본 (OFF 시 균일 r(Pc), g=0, p=pc).
  수용 기준 충족: `erosive_enabled=True`가 직전 커밋 골든과 **비트 동일**.
  **실측 편차** (기준 BATES + igniter, ON→OFF): peak Pc **−7.11%**, peak F **−7.41%**,
  연소시간 **+13.36%**, 총역적 **+1.58%** (같은 추진제·같은 Isp이므로 역적은 거의 불변 — 물리적으로 타당).
  계획서의 애초 추정 "1–5% 감소"는 과소평가였음.
  **판단 근거**: (a) LR의 α=1e-5, β=1.0은 constants.py 스스로 "미보정 placeholder"라 명시,
  KNSB용 공표 fit 없음(Insufficient Evidence). (b) openMotor는 침식 연소 모델이 아예 없음.
  (c) OFF가 함께 버리는 quasi-1D 축방향 압력 구배는 **절대값 최대 0.015 MPa**(플래토 8 MPa 대비)이고,
  α=0만 두고 구배를 남긴 경우와 균일 r(Pc)의 총역적 차이는 **0.03%** — 즉 quasi-1D 기구의 유일한 실질 효과는 LR 항.
  골든 3종: `baseline_3d_bates`(OFF), `..._igniter`(OFF), **`..._erosive`(ON — quasi1d 경로를 잠그는 유일한 테스트)**.
  GUI 노출은 1.4. **Gate: USER**.
- **1.4 (S, 완료)** GUI 노출: Propellant 그룹(콤보 4종 + ρ/탭수/유효 압력대/c*_ideal 요약, 기본 "Nakka - KNSB")
  + Simulation 그룹의 "Erosive burning (uncalibrated)" 체크박스(기본 해제).
  `get_config()`에 `propellant`/`erosive_enabled` 키 **추가**(개명 없음), `sim_worker` 전달.
  `_watch`가 QCheckBox(`toggled`)를 처리하도록 확장 — 기존엔 `valueChanged`만 가정해 체크박스가 조용히 무시됐을 것.
  **stats_panel 수정**: `KNSB_RHO_P`/`GAMMA` 상수 하드코딩 → `meta["propellant"]`에서 취득
  (volume loading, cf_ideal이 추진제에 따라 달라짐). theory_panel 수식을 코드와 일치시킴
  (체적 기반 m_gen, 서브셀 재초기화, erosive 선택적, 탭형 추진제). 창 제목에서 "KNSB" 제거.
  **실측 편차** (legacy → Nakka KNSB, η=0.976 유지): peak Pc **+0.44%**, peak F +0.28%,
  총역적 **−5.70%**, 연소시간 −5.46% (대부분 밀도 1841→1750, −4.9%).
  η_c*는 어떤 추진제 테이블을 쓰든 존재하는 실제 손실이므로 0.976 기본 유지(openMotor의 η=1은 모델의 공백).
  Phase 4의 openMotor 패리티 모드는 문서의 `losses.cstarEff`=1.0을 사용. **Gate: USER**.

**Phase 1 물리 수정 누적** (원본 → 현재, 기준 BATES + igniter, 1 mm):
peak Pc 8.255 → 8.140 MPa, 총역적 663.3 → 582.7 N·s (−12.1%), Delivered ISP 147.7 → 136.5 s,
mass_balance_ratio (측정 불가) → 0.997, 역적의 격자 수렴성 없음 → ±2%.

### Phase 2 — 모터 문서 & 파일 I/O (완료)
- **2.1 (M, 완료)** `alerts.py`(SimAlert: ERROR/WARNING/MESSAGE × GEOMETRY/CONSTRAINT/VALUE),
  `motor.py`(GrainSpec/NozzleSpec/SimSettings/RsimExtras/MotorConfig + `default_motor()`),
  `fileio/rsim.py`(YAML, 버전 + `_MIGRATIONS` 훅).
  **§4 스키마에서 의도적 이탈**: `.rsim`의 `data.grains[].properties`는 openMotor의 diameter/camelCase가 아니라
  **우리 dataclass의 SI 반경 필드명**을 그대로 쓴다. star는 파라미터화가 근본적으로 달라(우리: 밸리/팁 반경+필렛,
  openMotor: pointLength/pointWidth) 공통 스키마가 불가능하므로, 손실 변환은 경고를 낼 수 있는 `ric.py`에 격리.
  **부수 버그 수정**: BATES에 검증자가 없어 `core_radius >= outer_radius`가 통과했고, 이때 m_prop=0·Ab=0인 채로
  시뮬레이션이 조용히 돌아 무의미한 값을 냈다. `validate_bates_params` 신설 + GUI `_GRAIN_VALIDATORS` 등록.
- **2.2 (M, 완료)** `fileio/ric.py`. 직경↔반경, camelCase 매핑, `burnoutThrustThres` %↔분수 변환.
  임포트 시 엔진을 `0d_qs` + `cstar_eff=1.0` + `erosive=False`로 고정(openMotor 충실 재현 모드).
  **손실 지점은 침묵하지 않는다**: star/dxf는 `rocketSimProperties` 키로 우리 값을 쓰고 경고,
  openMotor가 쓴 Star는 임포트 시 **거부**(추측 금지). 미지 키는 `MotorConfig.ric_raw`로 무손실 왕복.
  누락 속성·미지 타입·상위 버전은 모두 예외. 속성명은 Phase 3에서 핀 클론으로 재검증할 것.

### Phase 3 — openMotor 비교 하니스 (0D 엔진보다 먼저: 골든이 TDD를 견인)
- **3.1 (L, 완료)** `tools/openmotor_compare/`: `clone.ps1`(staging 클론 + `PINNED_COMMIT.txt` 핀 +
  shim 설치), `shim/_find_perimeter_cy.py`, `gen_golden.py` → `tests/golden/openmotor/*.csv` + manifest.json.
  `.gitignore`에 클론 추가. 참조 모터 10종 완비. `docs/openmotor_notes.md` 작성.
  MIT/RCS 추진제(**16종이 아니라 17종**; 내장 총 20종) 전사 — 클론과 마지막 비트까지 일치 확인.
  config 기본값·`ric.py` 매핑을 소스로 확정.

  **계획서에서 이탈한 두 가지** (둘 다 실측 후 결정, notes §0에 기록):
  1. **`setup_venv.ps1`(py3.12)는 만들지 않았다.** motorlib/mathlib은 Qt-free이고 의존성
     (numpy/scipy/scikit-fmm/scikit-image/pyyaml)이 전부 test1 venv(py3.14.6)에 이미 있다.
     이 머신에 py3.12는 없다(3.13/3.14뿐). 별도 venv는 순수 중복.
  2. **`mathlib._find_perimeter_cy`는 Cython 확장이고 이 머신에 MSVC toolchain이 없다.**
     `grains/bates.py`가 최상단에서 `import mathlib`를 하므로 빌드 없이는 `import motorlib`가 실패한다
     (계획서의 "순수 파이썬 의존성" 전제는 틀렸다). `.pyx`를 음역한 shim으로 해결.
     shim은 skimage 위임이 **아니다** — `_get_perimeter`는 맵 중심에서 `shape/2-3` px 밖의 사각형을
     건너뛰어 그레인 OD 마스크 경계를 둘레에서 제외하는데, 이 한 줄이 답을 4배 바꾼다.

  **소스 대조로 드러난 계획서 오류 3건** (notes §1·§2·§6):
  ① `gasConstant = 8314.462618` (8314.0 아님) → Step 3.2.
  ② `burnoutWebThres = 0.001/39.37 = 2.54e-5` — 종전 `2.54e-4`는 **10배 오류**. `maxMassFlux = 2/0.001422`.
     `igniterPressure`는 모터 config에서 삭제된 키. `maxMachNumber`/`sepPressureRatio`/
     `flowSeparationWarnPercent` 누락. openMotor의 `FloatProperty`는 미설정 시 **최솟값**이 되고
     `setProperties`는 모르는 키를 조용히 건너뛰므로 export는 완전해야 한다.
  ③ `RIC_VERSION (0,4,0)` → **(0,6,2)**: 종전 코드는 오늘 openMotor가 쓴 파일을 "미래 버전"이라며
     거부했다. `"C Slot"`→`"C Grain"`, `"Star"`→`"Star Grain"`. `supportDiameter`/`invertedFins`는
     우리 형상에 없는 기능이라 export는 0.0/False를 쓰고 import는 그 외 값을 거부한다.

  **골든이 이미 증명하는 것**: `tests/test_openmotor_goldens.py`가 10종 전부에서
  `reg[k]-reg[k-1] == dt·r(P[k-1])`를 상대오차 **1e-15** 이내로 확인한다 — 탭 데이터 전사, 탭 선택
  규칙, 직전-스텝-압력 규약을 한꺼번에 고정한다. 각 노즐 목은 피크 Pc가 추진제 탭 구간 안에 들도록
  크기를 잡았다(그러지 않으면 골든이 최근접 탭 **외삽**을 시험하게 된다).
- **3.3 (M, 완료, 물리 변경 — USER 게이트)** **3D 초기 SDF 결함 수정.**
  `build_grain_sdf`가 초기 φ를 `sdf_from_mask_2d`(= **부호 마스크의 EDT**)로 만들고 있었다.
  `rocket_sim/CLAUDE.md`가 `reinitialize`에 대해 금지한 바로 그 구성 — Step 1.5는 재초기화만
  고쳤고 **초기 조건은 남겨뒀다.** 등위면이 복셀 격자에 양자화되어 marching cubes가 계단을 재고,
  **Ab(0)가 과다이며 격자를 조밀하게 해도 수렴하지 않았다.**

  | 복셀 (기준 star) | 1.4 mm | 1.0 mm | 0.7 mm | 0.5 mm |
  |---|---|---|---|---|
  | 종전 (mask EDT) | +3.29% | +4.26% | +4.51% | +4.35% |
  | 현행 (exact seed + skfmm) | −2.55% | −1.68% | −1.01% | **−0.65%** |

  **수정**: `grain_shapes.core_zero_field_2d`(포트 경계에서 정확히 0이 되는 필드; r(θ) 형상은
  `r - r_core(θ)`, 마스크 형상은 해석적 필드, 전부 `_port_mask_2d`와 동일하게 OD로 클리핑)
  + `core_sdf_2d`(skfmm 재거리화). **재거리화는 선택이 아니다**: 전선은 `phi -= r*dt`로 전진하고
  이는 |∇φ|=1인 곳에서만 정확히 r·dt만큼 움직이는데, `r - r_core(θ)`는 별 첨점에서 |∇φ|>1이다.
  (raw seed의 Ab(0)가 오히려 조금 더 좋지만 — 0.5 mm에서 −0.56% vs −0.65% — 그건 **면적**을 재는
  것이지 전선 **속도**가 아니다.)
  호출부 3곳 통일: `build_grain_sdf`, `ignition._core_wall_distance`(마스크 형상만; r(θ) 분기는
  반경 거리 그대로라 **비트 동일**), `regression2d.GrainRegressionMap`.
  `sdf_from_mask_2d`는 `core_boundary_polylines`(표시 전용)에만 남는다.

  **실측 편차** (코딩 전 선언치와 전부 일치):

  | 골든 | peak Pc | peak F | 총역적 | 연소시간 | 스텝 |
  |---|---|---|---|---|---|
  | `baseline_3d_bates` | **−0.837%** | −0.875% | −0.207% | −0.364% | 75 → 73 |
  | `..._igniter` | −0.020% | −0.021% | −0.235% | 0.000% | 73 |
  | `..._erosive` | +0.022% | +0.023% | **+2.427%** | +1.790% | 69 |

  압력 영향이 작은 이유: Step 1.6 이후 `m_gen`이 체적 기반이고, `mode="dynamic"`의 챔버 ODE는
  `ab`를 **읽지 않는다**(`ab`는 `quasi_steady` 분기 전용). erosive만 큰 이유: `ab`/`pb_profile`이
  quasi-1D 침식 항에 직접 들어간다. 결함은 **과도(transient)**이기도 하다 — 전선이 한 셀 전진하면
  skfmm 재초기화가 거친 영집합을 매끄럽게 만든다(중반 Ab 오차 −0.008%).
  **질량보존 3종 동반 확인**: `mass_balance_ratio` 6형상 0.983~1.021(종전 0.982~1.021, 실질 불변),
  `mass_consumed/m_prop`는 기준 BATES에서 0.956 → **0.980** 개선, `m_prop`는 복셀 카운트라 불변.
  star/finocyl의 0.92는 얇은 핀의 sliver 제거에서 오는 **기존** 값이다.
- **3.2 (S, 완료, 물리 정정)** `propellant.R_UNIVERSAL`: 8314.0 → **8314.462618**.
  **효과 (Nakka/MIT/RCS 탭)**: `bates_single` 골든의 kn→pressure 폐합에서 최대 상대오차
  **5.851e-5 → 3.459e-16**. `test_openmotor_goldens.py`가 10종 전부를 rtol 1e-12로 고정.
  KNSB c*_ideal 885.127 → 885.152 m/s.
  **효과 (legacy KNSB, 3D 골든이 쓰는 것)**: `c_star_ideal`는 **비트 동일**(891.440106864413).
  바뀌는 것은 `r_gas` **1 ulp**뿐(200.0 → 200.00000000000003), 이것이 챔버 ODE로 들어간다.
  **3D 골든 실측 편차**: peak Pc **+0.00013 / −0.00038 / 0.0 %**, peak F **+0.00013 / −0.00040 / 0.0 %**,
  총역적 **+0.0 / −0.00012 / +0.0 %**, 연소시간 **불변**(75/73/69 스텝 그대로).
  단, 개별 샘플의 최대 상대편차는 **6.5e-5(vc) / 9.5e-4(thrust, 테일오프) / 1.3e-7**로,
  1 ulp가 75 매크로 스텝에 걸쳐 증폭된 것이다(솔버는 결정론적 — 동일 코드 2회 실행이 비트 동일).
  코딩 전 예측 "+0.0030%"는 **틀렸다**: 3D 베이스라인은 Nakka가 아니라 legacy KNSB를 쓰므로
  c\*는 아예 움직이지 않는다. 골든 diff의 크기를 물리 변화의 크기로 읽지 말 것. Gate: headless.

### Phase 4 — 0D 엔진
- **4.1 (L, 완료)** `regression2d.py` + `grain_shapes.EndBurnerGrainParams`(0D 전용, `motor.ZERO_D_ONLY_SHAPES`;
  3D 엔진은 ERROR, 엔드버너는 최전방 그레인 강제 — openMotor와 동일). `.ric` 왕복 추가
  (End Burner에는 `inhibitedEnds`를 **쓰지도 읽지도 않는다** — openMotor에 그 프로퍼티가 없다).
  $A_b(w)=P_{core}(w)\max(L-e\,w,0)+e\,A_{face}(w)$, $V(w)=A_{face}(w)L_{reg}(w)$, dV/dw=−Ab 일관성.
  해석식: BATES / Rod&Tube / Conical / EndBurner. 나머지는 `GrainRegressionMap`(2D skfmm 거리맵).
  **핵심 설계 결정 — 씨앗(seed)**: openMotor는 불리언 코어맵을 씨앗으로 써서 등위면이 픽셀 계단이 되고
  $A_b(0)$가 약 +5% 과다다. 우리는 포트 경계에서 정확히 0이 되는 필드를 씨앗으로 주고 skfmm이
  거리로 재초기화하게 한다(= Step 1.5의 2D판). 기준 BATES map_dim=750에서
  $P_{core}(0)$: 마스크 씨앗 **+3.1%** vs 정확 씨앗 **+0.015%**.
  (Step 3.3에서 이 씨앗을 `grain_shapes.core_zero_field_2d`로 승격해 마스크 형상까지 포함시키고,
  3D 스택과 점화까지 같은 필드를 쓰게 했다.) Rod&Tube는 openMotor도 해석식이라 해석식을 준다.
  **귀결**: star/finocyl/moon/xcore/C/D에서 우리는 w≈0 근방에서 **openMotor보다 정확하다.**
  Phase 4.3의 첫 몇 샘플이 수렴하지 않는 것은 결함이 아니다.
  **실측**: 맵 vs 해석 BATES $A_b$ **≤0.011%** (계획 허용 0.5%). star 맵 $A_b(0)$는 자기 경계의
  구적(quadrature) 대비 **−0.000%**(map_dim 750).
  **계획서의 수용 기준 하나를 교체함**: "star 맵 Ab(0) vs 3D 측정 2% 이내" → 당시 불가능했다.
  맵이 아니라 **3D 쪽이 +4.3% 틀렸기** 때문(→ Step 3.3에서 수정, 이제 둘이 1% 이내로 일치).
  수용 기준은 구적(quadrature) 대비 비교로 대체했다(더 강한 기준).
  **openMotor Conical의 결함을 의도적으로 계승**: 원뿔벽이 수직으로 $w$ 후퇴하면 고정 $z$에서 반경은
  $w/\cos\alpha$ 증가해야 하는데 openMotor는 $w\cos\alpha$를 쓴다. 따라서 dV/dw+Ab가 $\sin^2\alpha$만큼
  어긋난다(반각 0.29°/1.15°/3.43°/6.84°/11.31° → 2.0e-5 / 3.0e-4 / 2.8e-3 / 1.2e-2 / 3.2e-2;
  $\sin^2\alpha$와 일치). 나머지 그레인은 전부 1e-11. **고치면 패리티가 깨지므로 그대로 두고 문서화**했다.
  핀 클론 대조: Conical의 Ab/V/webLeft가 4가지 inhibitedEnds 전부에서 **3e-16** 이내 일치,
  EndBurner는 정확 일치, Rod&Tube는 2.3e-16. Gate: headless.
- **4.2 (L, 완료)** `sim0d.py` quasi-steady (D2 의미론) + CLI 서브커맨드(`sim0d <file> -o out.csv`,
  `--parity`) + BATES 패리티. 손실 체인을 `nozzle.adjusted_cf(...)`로 추출해 3D/0D가 **공유**
  (`ballistics` 비트 동일 확인). 노즐 침식 $dD/dt=2(e_c P_c - s_c/P_c)$ 지원. 설계 검사 사전/사후 실행.
  채널: time,kn,pressure,force,exitPressure,dThroat + 그레인별 mass,massFlow,massFlux,regression,web.
  `propellant.pressure_from_kn`이 챔버 폐합의 **단일 구현**(골든 테스트도 이걸 검증한다).
  `regression2d`에 `peak_mass_flux` 추가 — 핀 클론의 `getPeakMassFlux` 대비 BATES/Rod&Tube **≤5e-15**,
  Conical/EndBurner **정확 일치**.

  **실측 패리티** (해석 형상 6종, 공통 시간축 불필요 — 샘플 수가 정확히 같다):

  | case | 샘플 | max\|ΔPc\|/Pc_peak | max\|ΔF\|/F_peak | Δ총역적 | Δt_b |
  |---|---|---|---|---|---|
  | bates_single | 67/67 | 8.5e-16 | 7.1e-16 | −2.2e-16 | 0 |
  | bates_stack3 | 67/67 | 1.1e-15 | 1.1e-15 | 0 | 0 |
  | bates_inhibited_both | 82/82 | 4.4e-16 | 3.8e-16 | +2.2e-16 | 0 |
  | bates_kndx_tab_crossing | 41/41 | 1.3e-15 | 1.2e-15 | +2.2e-16 | 0 |
  | rodtube | 39/39 | 1.0e-15 | 6.3e-16 | −6.7e-16 | 0 |
  | endburner | 316/316 | 2.6e-16 | 4.3e-16 | +3.8e-15 | 0 |

  계획 허용치(0.5% / 0.5% / 1스텝)를 **13자릿수** 넘겨 만족한다. 공식이 아니라 **이산화까지** 복제했기 때문이다.
  (openMotor 자신의 반올림 CSV(소수 5자리)가 아니라 전정밀도 골든을 쓴 것이 여기서 값을 한다.)

  **의도적 이탈 2건 (보고 전용, 압력·추력·후퇴에 무영향)**:
  ① openMotor의 `mass` 채널은 `regression`보다 **한 스텝 늦다**(`rho*V(reg[k-1])`를 샘플 k에 기록).
  우리는 `rho*V(reg[k])`를 기록하므로 `massFlow`/`massFlux`도 지연이 없다. 챔버 폐합이 질량을 전혀 읽지 않으므로
  Kn/Pc/F/regression/web은 영향 없음. 골든의 mass 열과 비교하려면 **한 샘플 시프트**할 것
  (`test_openmotors_mass_channel_lags_ours_by_exactly_one_sample`가 고정).
  ② `machNumber` 채널 없음(openMotor는 그레인·스텝마다 Newton 반복으로 구해 경고만 낸다).

  **map 형상(star/finocyl/moon/C)은 4.3으로**: 반올림 수준에 도달할 수 없고, 도달해서도 안 된다 —
  우리 regression map은 정확한 포트 경계에서 skfmm을 시작하고 openMotor는 불리언 픽셀 마스크에서 시작한다.
  Gate: headless.
- **4.3 (M, 완료)** 맵 형상 패리티 + per-grain massFlux 체인. 실측치는 `docs/parity_report.md`.
  **massFlux 체인**: openMotor 자신의 `regression`·`massFlow` 열로 우리 `peak_mass_flux`를 구동하면
  3단 BATES 스택에서 최대 상대오차 **1.6e-14**.

  **`regression2d` 맵의 결함 2건을 발견·수정** (둘 다 openMotor에서 무비판적으로 가져온 것):
  ① **OD 3픽셀 컷**을 그대로 베꼈다. openMotor는 마스크된 맵의 가장자리를 지우려고
  `shape/2 - 3` px 밖을 건너뛰는데, 전선이 케이스 벽에 **접선**으로 닿으면 실제 연소면의
  O(1) 비율을 지운다(moon 마지막 샘플 둘레 −17.9%, 격자를 조밀하게 하면 절반씩 줄어드는 O(dx) 손실).
  우리 맵은 마스크가 없으므로 **OD 반경에서 정확히 자르면 된다** → 해석해 대비 0.04%.
  ② **씨앗을 OD로 클리핑**하고 있었다. C/D grain의 포트는 케이스까지 뻗으므로, 클리핑하면
  **케이스 벽 조각이 영집합에 들어가 연소면으로 계수된다**(C grain 초기 둘레 **+7.1%**).
  `grain_shapes.port_field_2d`(클리핑 없음)를 신설해 맵이 그것을 쓰게 하고,
  `core_zero_field_2d`(= `max(port_field, r - R)`, 3D·점화용)는 그대로 뒀다 → 3D 골든 비트 동일.
  결과: C grain 초기 둘레 **−0.13%**, D grain **−0.08%**, moon 전 구간 ≤0.4%.

  **판정 근거(외부 기준)**: moon burner는 모든 web에 닫힌 해가 있다(오프셋 원 ∩ OD).
  C/D grain의 초기 둘레도 닫힌 해가 있다. 게다가 우리 맵은 **coarea 항등식**
  $dA_{face}/dw = -P_{core}$을 6형상 전부에서 ≤0.9%로 만족한다(3픽셀 컷을 쓰면 2.4~12.7% 위반).

  **계획서 허용오차 정정**: 맵 형상 "Pc RMS 2%, 피크 2%"는 **정확한 구현과 양립하지 않는다.**
  openMotor가 접선 구간에서 연소면을 지우므로 2%에 들어가려면 우리도 지워야 한다. 대신 고정한 것:
  역적 ≤2%(실측 1.08~1.60%), 연소시간 ≤1스텝, 초기 구간 Pc ≤0.6%(cslot은 슬롯이 첫 샘플부터
  케이스에서 끝나므로 ≤1.5%), 그리고 **후반 발산의 방향과 원인**(우리 Kn이 높고, 그 Kn이 해석해와 맞음).
  Star는 파라미터화가 달라 비교할 모터 자체가 없다. Gate: headless.
- **4.4 (M, 완료)** 0D transient-ODE(`engine="0d_ode"`): 공유 chamber ODE, igniter 소스항 +
  시드압(`settings.igniter_pressure` — openMotor가 0.5.0에서 지운 키의 원래 의미), 고정 dt,
  blowdown(별도 분기 없음 — 소스가 0이 되면 루프가 그대로 감압시킨다). 실측은 `docs/parity_report.md` §5.

  **계획서의 수용 기준을 철회함** (4.3의 맵 형상 허용오차와 같은 구조). "기준 BATES 플래토가 QS 대비
  ≤1%"는 **질량을 보존하는 구현과 양립 불가능하다.** 챔버 가스 질량은 $\rho_c V_c$이고 $V_c$는 연소면이
  후퇴하며 커지므로, 올바른 생성항은 Sutton의 $(\rho_p-\rho_c)A_b r$이다. openMotor(= `0d_qs`,
  `pressure_from_kn`)는 $\rho_c$를 버리는 표준 $\rho_p\gg\rho_c$ 근사를 쓴다. 버려진 양이
  생성항의 $\rho_c/\rho_p\approx1.1\text{–}1.2\%$이고 $P_c\propto K_n^{1/(1-n)}$가 이를 증폭한다:

  $$\Delta P/P = -(\rho_c/\rho_p)/(1-n)$$

  기준 BATES(점화기 OFF): peak $P_c$ **−1.64%**(legacy, n=0.32) / **−2.66%**(Nakka, n=0.52),
  측정 비 0.983324 / 0.972332 vs 예측 0.983801 / 0.974240. **총역적은 +0.049% / +0.039%로 거의 불변** —
  두 엔진 모두 장전 추진제를 정확히 한 번 배출하고 $C_f$는 2.7%의 압력차를 거의 안 느낀다.
  그레인 연소시간 +1.4/+1.5%, 그 뒤 0.09~0.12 s의 blowdown 꼬리.

  대신 고정한 것 (`tests/test_sim0d_ode.py`, 38개):
  - $A_b$ 피크에서 **보존형 폐합 잔차 <1.5e-3**, **준정상 잔차 = $\rho_c/\rho_p$ (rel 10%)**,
    그리고 후자가 전자의 10배 이상. → 어느 고정점에 앉았는지가 판정된다.
  - 남는 잔차는 **오차가 아니라 챔버의 1차 지연**: residual $= \tau\dot\rho_c/\rho_c$,
    $\tau = V_c c^*/(C_d R T_0 A_t) \approx 14.3$ ms. $\Delta t\to0$에서 **0으로 안 간다**(2.5e-4).
    항등식이 rel 5%로 성립. 0으로 몰지 말 것.
  - **질량 원장이 $O(\Delta t^2)$로 0에 수렴**: −0.353% → −0.048% → **−0.0033%**.
  - `v_dot=0.0` 기본값이 종전 rhs와 **비트 동일** → 3D 골든 3종 무변경(rtol 1e-12).
  - endburner는 $V_c(0)=0$이라 `rsim.vc_extra` 없이는 ERROR(보고형, raise 아님).

  CLI: `python -m rocket_sim.cli sim0d motor.rsim --engine 0d_ode`. `--parity`는 `0d_qs`를 강제한다
  (보존형은 openMotor를 재현할 수 없다). Gate: headless → **Phase 4 종료 USER 게이트**.
- **4.5 (S, 완료 — 물리 변경, 골든 3종 재생성)** 3D 챔버 ODE 보존형화. 4.4가 드러낸 결함:
  `SimulationState.step`이 매크로 스텝 사이에 $V_c$만 갱신하고 $\rho_c$는 유지하므로
  스텝마다 $\rho_c\Delta V_c$의 가스를 **무에서 만들었다** — 실효 생성항 $(\rho_p+\rho_c)A_b r$,
  즉 올바른 항의 **부호가 반대**(준정상은 *생략*할 뿐이므로 3D가 같은 척도에서 2배 나빴다).
  실측: $\int\dot m_{out}/\int\dot m_{gen} = 1.00773$ — 노즐이 그레인보다 0.773% 많이 배출.

  수정: `step`이 스텝 **시작** 시점의 `self.vc`와 `v_dot = (vc_new − self.vc)/dt_macro`를 넘긴다
  → $V_c(t)$가 스텝 경계를 넘어 연속이고 $\rho_c V_c$가 보존된다(rhs는 4.4에서 준비됨).

  | case | peak $P_c$ | $t_b$ | 총역적 | 원장 |
  |---|---|---|---|---|
  | bates | **−1.77%** | +0.18% | **−1.55%** | 1.00773 → 0.99816 |
  | igniter | **−1.92%** | 0.00% | **−1.53%** | 1.01417 → 1.00327 |
  | erosive | **−2.09%** | 0.00% | **−1.76%** | 1.01724 → 1.00522 |

  GUI 기본값(Nakka): peak $P_c$ −1.48%, $t_b$ +1.67%, Delivered ISP 136.455 → 136.055 s (−0.29%),
  `mass_balance_ratio` 0.99689 → **0.99998**.

  **`v_dot`은 복셀 증분이어야 한다.** `m_gen`용 평활 Heaviside 소기 체적을 쓰면 안 된다 —
  두 체적 측정치가 점화 시 **14%** 어긋나므로(그 둘이 `mass_balance_ratio`의 양변)
  기저를 섞으면 $V_c(t)$가 불연속이 되어 누수가 되살아난다. 계단현상은 1.4% 보정항만
  변조하므로 무해(플래토 TV 2.966 → 3.018).

  **⚠ 또 하나의 상쇄 노출**: 유령질량 +0.77%가 `mass_generated`(평활)가 `mass_consumed`(복셀)보다
  ~1% 낮게 읽히는 기존 불일치를 가리고 있었다. 제거하니 Isp/kg **소모**가 135.96 → 134.27 s로
  내려갔고, Isp/kg **배출**(= ⟨$c^*C_f/g_0$⟩, 노즐 성질)은 137.01 → 136.84 s로 거의 불변.
  이것이 정상 서명이다. `mass_balance_ratio`가 그 1%를 감시하며 움직이지 않았다. **스케일 보정 금지.**

  테스트: `test_mass_conservation.py`에 출구측 원장 3종 추가($V_c$ 연속성 / blowdown v_dot=0 /
  $\int\dot m_{out}\approx\int\dot m_{gen}$). 315개. Gate: **USER (GUI 확인)**.

### Phase 5 — GUI 개편 (openMotor식 단일 창)
- **5.1 (M, 완료)** 기존 GUI 위에 문서 컨트롤러 + File 메뉴: `gui/document.py`(`MotorDocument` —
  New/Open/Save/SaveAs/Import·Export .ric, 현재 경로 + dirty 플래그 소유, 다이얼로그 실행),
  `param_panel`에 `to_motor_config()/apply_motor_config()` 어댑터. 5개 탭 유지.

  **핵심 설계**: `to_motor_config`는 `get_config()`를 재사용(저장이 실행과 같은 검증을 거치고 shape→params가
  단일 소스). `apply_motor_config`는 그 역함수(수작업; 그레인 필드 추가 시 둘 다 고쳐야 함). 왕복은
  위젯 소수 자릿수까지 정확 — `test_gui_document.py`가 형상별로 고정. **지름↔반경(×2)·점화기 g↔kg(×1e3)
  경계를 양방향으로 넘는 유일한 지점.**

  **함정 2건**: ① dirty 플래그가 둘 — `ParamPanel._is_modified`(다음 Start가 재구성해야 하나, Start가 클리어)
  vs 문서의 `dirty`(미저장 편집 있나, save/load가 클리어). 같은 `config_changed` 시그널이 먹이되 클리어 시점이
  다르다. ② `RsimExtras.chamber_diameter/length` 신설 — 엔진은 `vc_extra`만 읽지만 그건 보어를 역산 못 하므로
  왕복용. 0 = unset → `_apply_chamber`가 그레인에 밀착 + vc_extra를 길이로 흡수. `from_dict`에서 optional이라
  pre-5.1 `.rsim`도 로드됨.

  임포트한 `.ric`은 **untitled**로 열림(Save가 .ric 손실 재export 대신 우리 .rsim을 쓴다) + engine은 항상 "3d"
  (이 패널은 3D 솔버 GUI; `fileio/ric.py`가 단 0d_qs 태그는 5.2의 0D 경로에서 반영). `main_window`는 viz→VTK라
  offscreen 임포트 불가 → 메뉴는 네이티브 무이벤트루프로, document/어댑터는 offscreen으로 테스트.
  **Gate: USER 확인됨** (File 메뉴·타이틀; .ric은 아래에서 별도 검증).

  **후속 수정 — `.ric`는 평문 YAML이 아니다 (실물 검증에서 발견)**: openMotor는 pyyaml **FULL**
  Dumper/Loader로 왕복하며 `version`은 파이썬 튜플, `type`은 Enum `fileTypes.MOTOR` —
  실제 파일에는 `!!python/tuple`·`!!python/object/apply:uilib.fileIO.fileTypes` 태그가 있다.
  따라서 (a) 우리의 평문 export는 openMotor의 `type != fileTypes.MOTOR` 검사에서 **거부**됐고
  (list version이었다면 migration dict 조회에서 unhashable로 크래시), (b) openMotor가 쓴 실제
  파일은 우리 `yaml.safe_load`가 **ConstructorError**로 거부 — 게다가 ValueError가 아니라서
  GUI except를 뚫는 미처리 예외였다. 기존 테스트가 합성 평문 YAML만 먹여서 3.1부터 잠복.
  수정: `_RicLoader`(SafeLoader + 정확히 그 두 태그만 — openMotor의 임의 객체 실행 결함은
  **계승하지 않음**), `_RicDumper`(두 헤더 태그 방출), yaml 파스 오류는 ValueError로 정규화
  (rsim.loads도 동일). **핀 클론의 실제 saveFile/loadFile로 교차 검증**: 양방향 로드 성공 +
  전체 순환(우리 export → openMotor 시뮬 vs 우리 0d_qs) peak Pc·역적·샘플 수 **정확히 0 차이**.
  테스트 339개.
- **5.2 (L, 완료)** 단일 창 전환: `main_window.py` 재작성(QSplitter — 좌 QScrollArea(MotorPanel) /
  우 Results·Statistics·3D View·Theory 탭), `motor_panel/grain_forms/editor_dialogs` 신설,
  `param_panel.py` **삭제**(어댑터 API가 MotorPanel로 이주 — document.py는 duck-typing이라 무변경).
  `sim_worker.run_0d`: 0D는 워커에서 **통짜 실행** 후 `sim0d_done` 단일 payload(채널 테이블 + 알림 +
  요약 스칼라 + port_area0). progress 시그널은 생략 — 0D 전체 런이 1초 미만이라 표시할 진행이 없다.
  기존 3D 경로·payload 키 불변(`worker_config_from_motor`가 MotorConfig에서 파생 — 단일 config 경로).

  **GUI에서 0D 엔진 최초 노출**: 엔진 콤보(3d/0d_qs/0d_ode), 엔진별 위젯 게이팅(voxel/dt_macro/
  max_time/erosive/점화모드=3D 전용, timestep=0D 전용, 점화기=3d+0d_ode — 0d_qs는 챔버 상태가 없다).
  **그레인 리스트**(Add/Edit/Remove/Up/Down + 코어 윤곽 CSV): 0D 스택 지원, endburner 포함 전 형상 제공.
  엔진이 못 도는 모터는 편집기가 아니라 `motor.validate()`가 Start에서 거부(3D 다중 그레인/endburner).
  `GrainForm.grain()/set_grain()`이 새 왕복 경계(지름×2·g↔kg; m↔mm ulp 때문에 rel 1e-9 비교).

  **VTK lazy**: main_window이 viz_panel을 모듈 레벨에서 임포트하지 않음 — 3D View 탭 체크박스의 첫
  토글이 임포트(`_enable_viz`). 결과: **main_window이 offscreen 임포트 가능** →
  `test_gui_main_window.py`가 큐잉된 워커 왕복 0D 런 2종을 end-to-end로 돌리고, GUI 경로에서
  0d_ode 플래토 < 0d_qs(0.5~5%)를 물리 검증. 프레임 캐시는 viz 활성 시에만(켜기 전 시작한 런은 미기록).
  VTK 기동 자체는 `tools/gui_smoke_native.py`(네이티브, 무이벤트루프: 3D 3스텝+캐시+pause+0D 런까지 확인).
  물리 무변경(골든 비트 동일). **Gate: USER (대형)**.

  **1차 게이트 피드백 반영 (레이아웃 개편)**: ① QSplitter+3열이 입력을 가림 → **단일 열 430px
  고정**(세로 스크롤만, 사용자 명시 요구: 조절 가능보다 고정이 낫다), 컴포넌트 5종(Nozzle/
  Propellant/Chamber/Ignition/Simulation)은 그레인처럼 **리스트 요약 + Edit 다이얼로그**로.
  다이얼로그 위젯은 패널 상태 **그 자체**(어댑터·_watch가 보는 동일 객체 — 라이브 적용, Close만;
  그레인 다이얼로그는 값 복사 + Cancel — 서로 다른 게 맞다, 테스트가 공유를 고정). ② **로드 함정**:
  실행 불가 상태로 저장된 문서를 열기가 거부 → 본인 파일을 영영 못 여는 덫. `_apply_loaded`가
  무조건 열고 검증 에러는 노트로 표시(실행 차단은 Start의 몫). ③ **그레인 2D 단면 미리보기**
  (`grain_forms.draw_grain_cross_section`): 시뮬레이터가 시드하는 `core_boundary_polylines` 필드
  그대로 — 미리보기가 곧 연소할 형상이다(DXF 검수 용도 정확). 리스트 아래(선택 그레인) +
  그레인 다이얼로그(라이브; 편집 중 무효 형상은 검증 메시지). 테스트 370개. **Gate: USER 재확인**.
- **5.3 (M, 완료)** 결과 영역: `plot_panel.py` 재작성 — 4개 `_PlotCell`(셀마다 자체 캔버스 + 채널 콤보,
  2×2 유지) + 타임 슬라이더. 패널은 물리를 모른다: main_window의 `_series_from_channels`가 표시 단위·
  per-grain 컬럼·범례까지 준비하고 패널은 저장/선택/그리기만(0D `set_data` 통짜 / 3D `begin_run`+
  `append_sample` 스텝). 0D 채널 11종(Pc/F/Ab/Kn/Pe/ΔD목 + per-grain mass/ṁ/G/regression/web —
  멀티그레인이면 그레인당 선 1개 + 범례). 슬라이더 → `cursor_moved(index)` → 4플롯 커서선 +
  `grain_image_panel.set_sample` + (3D·빌드 후) `viz_panel.show_time(t)`(최근접 프레임; 프레임은
  연소 구간만 캐시되므로 blowdown 시각은 마지막 프레임에 정지).
  `grain_image_panel.py` 신설: 그레인별 **표시용** web map(워커 `_display_maps`, DISPLAY_MAP_DIM=300,
  OD 밖 NaN, conical/endburner는 캡션) imshow + 슬라이더 시점 전선 contour — **contour level이 곧
  regression 채널 값**(map의 level set이 그 web에서의 연소 윤곽이라는 regression2d 자체 구성).
  물리 무영향(표시용 맵은 물리가 안 읽음). **함정**: web_map은 [x,y]("ij") 인덱싱 — imshow/contour에
  `.T`+`origin="lower"` 필수, 아니면 비대칭 포트(moon/C)가 거울상. 테스트 374개. **Gate: USER**.
- **5.4 (M, 완료)** 추진제 편집기 + 단위 환경설정. **원칙: SI는 유리(glass)까지만** — 엔진·문서·.rsim·골든은
  전부 SI 불변, 단위는 표시 경계에서만.
  `gui/units.py`: `UnitPreferences`(모듈 싱글턴, config dir의 preferences.yaml에 영속 — 모터 문서에는
  절대 안 들어감; 단위는 사람의 취향이지 모터의 속성이 아니다) + `LengthSpin`(**항상 mm 저장**,
  textFromValue/valueFromText로 활성 단위만 렌더 — 단위 전환이 저장값을 비트 하나도 못 건드림, 테스트 고정).
  psi 환산 6895 = openMotor 자신의 상수(우리 psi 표시값 = openMotor 표시값).
  플롯 채널 **키는 무단위**("Pressure") — 콤보 항목이라 단위 전환을 견뎌야 함; 단위는 축 라벨에만, 런마다 발행.
  입력칸은 즉시 재렌더, 플롯/통계는 다음 런부터(다이얼로그가 명시). stats_panel 압력/추력/역적/질량/길이 단위화.
  `fileio/propellants.py`: 사용자 라이브러리 YAML(문서는 추진제를 통째로 내장하므로 라이브러리 없는 머신에서도
  .rsim이 동일하게 열림). `gui/propellant_editor.py`: 내장 읽기전용(clone-to-edit), 사용자 CRUD, 탭 테이블,
  r(P) 미리보기(테이블 숫자 그대로 — 오타가 곡선 단절로 보임), 저장 검증은 엔진과 같은
  Propellant/PropellantTab 생성자. 동명 추진제의 문서-라이브러리 데이터 불일치는 경고(다음 런/저장은
  라이브러리 우선). Edit 메뉴: Preferences... / Propellant library.... 테스트 386개. **Gate: USER**.
- **5.5 (M)** Undo/Redo(Edit 메뉴), Help→Theory 다이얼로그(theory_panel 임베드)+About(openMotor 크레딧),
  `fileio/csv_export.py`(채널+그레인 셀렉터; stats_panel.write_csv 헤드리스 호출 보존) + `fileio/eng.py`
  (RASP 헤더+추력쌍 ≤32점 데시메이션+역적 등급 문자). `.bsx`는 선택적 후속 S 커밋(드롭 가능, D6). **Gate: USER**.

### Phase 6 — 확장 기능 (각 스텝 독립 드롭 가능)
- **6.1 (M)** 실측 오버레이+특성화: `fileio/testdata.py`(CSV+열 매핑+리샘플), `ext/characterize.py`,
  Results 오버레이(점선)+"Characterize..." 다이얼로그.
  피팅: (다중시험) $\bar r = W_{tot}/t_b$, $\bar P$ 쌍들의 log-log 최소제곱; (단일시험) 측정 Pc(t)와 Ab(w)로
  $r(t)=C_d P_c A_t/(\eta \rho_p c^* A_b)$ 적분→(Pc,r) 샘플 회귀; $\eta_{c^*}=(A_t\int P_c dt/m_p)/c^*_{ideal}$.
  "추진제 탭에 기록" 버튼. **Gate: USER**.
- **6.2 (M)** `ext/twophase.py` + σp: Nakka th_2phf 수식 전사(응축상 분율 ψ, $R'=(1-\psi)R$,
  $\gamma'=\frac{(1-\psi)C_p+\psi C_s}{(1-\psi)C_v+\psi C_s}$ → c*/Cf/Isp 보정), $r=a e^{\sigma_p(T_g-T_{ref})}P^n$.
  ψ=0, σp=0 기본 → **비트 동일 테스트 필수**. KNSB ψ≈0.44 시 c*/Isp −5~−10% 수준(실측 기록). **Gate: USER**.
- **6.3 (M)** `ext/hardware.py`: 재료 표(6061-T6 σ_y=276 MPa 등, 출처 docstring), MEOP=max(Pc)·(1+margin),
  $t_{min}=\mathrm{MEOP}\cdot SF\cdot r_i/\sigma_y$ (t/D>0.1 경고), 라이너/캐스팅 튜브 → 유효 그레인 OD 반영은
  **명시적 "apply to grains" 액션**(무단 변경 금지), 관성 질량 추정 → stats/알림 연동. **Gate: USER**.
- **6.4a (S, 타임박스 1세션)** RocketCEA 스파이크: test1 venv(py3.14, 실패 예상) + tools venv(py3.12).
  결과를 `docs/thermochem_feasibility.md`에 기록. 제품 코드 없음. Gate: headless.
- **6.4b (M)** `ext/thermochem.py` + `data/thermochem/*.json` (Pc별 T0/M/γ 테이블 — 6.4a 성공 시 CEA 생성,
  실패 시 Nakka/ProPEP 공표값), 추진제 편집기 "Generate tabs from thermochem" 버튼(k,t,m 갱신; a,n은 경험값 유지).
  편차: 사용자 명시 액션 시에만. **Gate: USER**.

### Phase 7 — 3D 다중 그레인
- **7.1 (L, 무편차 리팩토링)** `ballistics.py`에서 `ChamberModel`(ODE·blowdown)과 `GrainState3D`(φ·측정·슬리버)
  추출; `SimulationState`는 조합 래퍼로 공개 속성 표면 유지(sim_worker가 읽는 `.pc/.thrust/.ab/.phi/...`).
  **수용 기준: 골든(ON/OFF 변형) 비트 동일.** Gate: headless.
- **7.2 (L)** `motor3d.py` MotorSim3D: 그레인별 그리드(OD/길이에 맞춤), per-step 그레인별 측정→level-set 전진→
  $\dot m_{gen}=\sum$, $A_b=\sum$, $V_c=\sum V_{free,i}+\sum V_{gap}+vc_{extra}$ → 공유 ChamberModel → 추력.
  총 복셀은 D11 정책(경고+동의, 하드 캡 없음). 점화: 다중 그레인 기본 full_core, partial은 그레인별 화염 도달
  시간 오프셋(축거리/v_flame). GUI 단일 그레인 제한 해제.
  검증: 동일 BATES 2개 → Ab≈단일×2 (1% 이내), 플래토 Pc vs 0D-ODE 2그레인 5% 이내. **Gate: USER**.
- **7.3 (M, 플래그 게이트)** `quasi1d.py`에 `g_inlet=0.0` 파라미터(유일 허용 변경) → 그레인 k+1 입구 유량 체인
  (erosive.enabled 시만). OFF 비트 동일 테스트. Gate: headless.
- **7.4 (M)** 다중 그레인 3D 시각화: viz_panel이 (grid, phi, z_offset) 리스트 수용, 축방향 배치 렌더,
  payload에 `phis` 키 추가(기존 `phi` 키 보존). **Gate: USER (네이티브)**.

### Phase 8 — 패키징
- **8.1 (L, 코딩 완료 — USER 게이트 대기)** `packaging/{rocket_sim.spec, build.ps1, rthook_env.py, README.md}`
  + `src/rocket_sim/selftest.py`. onedir, console=False, name RocketSim. **721 MB**
  (vtk.libs 263 / llvmlite 115 / PySide6 102 — 전부 load-bearing, 상세는 packaging/README.md).
  **py3.14 리스크는 무효**: PyInstaller 6.21.0이 본 venv(3.14.6)에서 그대로 설치·빌드된다 —
  계획서가 예산 잡은 py3.12/3.13 전용 빌드 venv **불필요**(6.4a rocketcea와 동일한 결말: "3.14 휠 없음"
  가정이 두 번 다 낡았다). requirements에 핀.
  **`--selftest`(10종)가 빌드 게이트**: PyInstaller 번들은 기동에 실패하지 않는다 — 잘 뜬 다음 UI 세 번째
  클릭에서 죽는다. 실제 지뢰 4종을 의도적으로 밟는다: ① **skimage는 lazy_loader 패키지** —
  `skimage.measure`가 import가 아니라 *속성 접근*에서 해결되므로 정적 그래프에 안 보이고, 빠뜨리면
  **사용자의 첫 3D 스텝에서 marching cubes가 죽는다**(`collect_submodules("skimage")`).
  ② **numba 캐시는 소스 모듈 옆에 쓴다** — 번들에서 그건 읽기 전용 PYZ(Program Files 밑일 수도) →
  `rthook_env.py`가 `NUMBA_CACHE_DIR`를 `%LOCALAPPDATA%\rocket_sim\numba_cache`로 돌리지 않으면
  매 기동마다 전 커널 재컴파일(~4 s). ③ **thermochem 테이블은 `Path(__file__).parents[1]/"data"`로 해결** —
  spec이 `rocket_sim/data`로 정확히 매핑해야만 존재하는 경로. ④ **VTK 파이썬 표면은 동적 임포트**
  (`collect_all('vtkmodules','pyvista','pyvistaqt')`). exe는 console=False라 **exit code가 계약**이고
  `build.ps1`이 그걸로 빌드를 실패시킨다.
  selftest는 `MainWindow`(위젯 499개)까지 구성해 gui/ 밑 hidden import 누락을 잡되 `show()`/`exec()`는
  안 한다 → **VTK 인터랙터 자체는 실제 디스플레이가 필요하므로 유일하게 사람이 확인할 몫**.
  실측: frozen selftest 11/11, exe 기동 후 15 s 생존(working set 236 MB, 창 제목 정상),
  물리 수치는 unfrozen과 동일(peak Pc 7.031/6.843 MPa, Ab 122.34 cm²). **806 MB**.

  **⑤ 게이트 실패 1건 → 수정 (가장 교훈적인 실패): 애니메이션 export가 exe에서 gif/mp4 둘 다 실패.**
  소스에선 gif가 멀쩡히 됐다. exe가 뱉은 메시지는 `ModuleNotFoundError: Install imageio ... pip install
  imageio` — **imageio는 이미 설치돼 있었다. 메시지가 엉뚱한 곳을 가리키고 있었다.**
  진짜 원인: `imageio/__init__.py:21`이 `__version__ = get_version("imageio")`로 **자기 dist-info
  메타데이터를 import 시점에 읽는다.** `collect_submodules`는 코드만 모으고 **메타데이터는 안 모으므로**
  번들에서 `importlib.metadata.PackageNotFoundError`가 나는데, **그게 `ModuleNotFoundError`의 서브클래스**다
  → pyvista의 `except ModuleNotFoundError` 가드가 *메타데이터* 오류를 잡아 *패키지 없음*으로 오보했다.
  **규칙: `importlib.metadata`로 자기 `__version__`을 읽는 패키지는 `copy_metadata`가 필요하다 —
  즉 `collect_submodules`가 아니라 `collect_all`.** 그리고 `PackageNotFoundError`가 `ModuleNotFoundError`인
  탓에 import를 감싼 맨 `except ModuleNotFoundError`는 이 오류를 오분류한다.
  mp4는 `imageio_ffmpeg` 자체가 미설치였다 → **ffmpeg 바이너리(84 MB)를 번들에 동봉**(721→806 MB).
  exe 사용자에게 "pip install 하세요"는 줄 수 없는 조언이므로 제품 판단. 빼면 721 MB로 돌아가고 gif만 동작
  (`animation.export_meshes`가 깔끔한 RuntimeError) — packaging/README.md에 되돌리는 법 명시.
  부수: export 창 크기 720×540 → **720×544**(H.264는 16×16 매크로블록이라 ffmpeg가 540을 544로 **조용히
  리샘플링**했다 — 내보낸 영상이 렌더한 프레임이 아니게 된다. 두 축 다 16의 배수 → 픽셀 정확).
  **selftest가 이 결함을 잡아 빌드를 실패시켰다** — export 체크가 실제 .gif/.mp4 파일을 쓰기 때문
  (import만 했으면 통과했을 것). 이것이 selftest를 두는 이유의 실증.
  **Gate: USER — exe 직접 실행 후 3D View 체크 → 3D 1회 → 애니메이션 export(gif/mp4) 1회.**
- **8.2 (S, 코딩 완료 — USER 최종 인수 대기)** 아이콘/버전 리소스/README/CLAUDE.md 최종화 + 최종 스위프.
  **아이콘은 생성물**(`tools/make_icon.py`): 시뮬레이터 자신의 `grain_shapes.core_boundary_radius`로 그린
  **실제 star 그레인 단면** — 레벨셋을 시드하는 바로 그 r(θ)다(손으로 흉내낸 그림이 아님).
  버전은 `rocket_sim.__version__` **단일 출처** → `packaging/version_info.py` → exe 리소스 + Help▸About
  (둘이 어긋날 수 없음). **함정**: `version_info.py`의 *경로*를 `EXE(version=...)`에 넘기면 PyInstaller가
  그 파일을 **하나의 bare expression으로 `eval()`** 하므로 import가 있는 모듈은
  `Failed to deserialize VSVersionInfo...`로 죽는다 → spec이 **import해서 객체로** 넘긴다
  (`api.py:618`이 `VSVersionInfo` 객체를 직접 받는다).
  `test1/README.md` 재작성(구버전은 py3.13·없는 `docs/assumptions.md`·없는 CLI 진입점을 안내하고 있었음):
  3엔진 표, 형상 목록, 파일 포맷, **정직한 정확도 절**(패리티 수치 + erosive OFF 근거 + "테스트를 대체하지
  않는다"), **openMotor 크레딧(D8 요구)**. 루트 CLAUDE.md의 회귀 기준을 `motor_data.csv`(폐기됨) →
  `tests/golden/`으로 정정. test1/CLAUDE.md에 패키징 절 + Bash cwd 함정 추가.
  최종 스위프: **495 테스트 통과**, 패리티+골든+질량보존 102개 명시 통과, frozen selftest **11/11**,
  exe 리소스 확인(ProductName/FileVersion 1.0.0/LegalCopyright). **Gate: USER 최종 인수**.

---

## 6. 테스트·회귀 전략 요약
1. 기존 55 테스트 전 커밋 그린.
2. `test_3d_regression.py` 골든 비트 동일(rtol 1e-12); 재생성은 물리 변경 스텝(1.3~1.7, 3.2, 3.3)만, 정량 근거 필수.
   **rtol 1e-12는 1 ulp 변화도 잡는다**(3.2 참조) — 골든 diff의 크기를 물리 변화의 크기로 읽지 말 것
   (7.1은 재생성 **금지** — 비트 동일이 수용 기준).
3. `test_openmotor_parity.py`: 골든 10종, 해석 형상 0.5%/맵 형상 2% 급 허용오차(§5 Phase 4).
   openMotor 미설치 환경에서도 실행 가능(골든 커밋됨).
4. 교차 검증: 0D-ODE 플래토 vs 0D-QS ≤1%; 3D 다중 vs 0D-ODE ≤5%.
5. GUI: 비-VTK 위젯 offscreen 스모크; VTK 창은 네이티브 무이벤트루프 스크립트.
6. 확장 기능 OFF 기본값 비트 동일성 테스트(ψ=0, σp=0, erosive off).

## 7. 리스크 레지스터
| 리스크 | 완화 |
|---|---|
| RocketCEA on Windows/py3.14 (설치 실패 확실시) | D7 테이블 기반; 6.4a 스파이크는 py3.12; KNSB/KNDX/KNSU 테이블은 무조건 동봉 |
| PyInstaller + VTK/pyvista/numba on py3.14 | collect_all + 런타임 훅; 실패 시 py3.12/3.13 빌드 venv; --selftest 스모크 |
| ~~scikit-fmm 최신 파이썬~~ | **해소**: scikit-fmm 2025.6.23이 py3.14에서 소스 빌드됨(Step 1.5에서 도입, 이제 test1 의존성) |
| ~~openMotor 하니스 venv/빌드~~ | **해소**(3.1): 별도 venv 불필요(test1 venv로 구동). Cython 확장은 `shim/_find_perimeter_cy.py` 음역으로 우회 — MSVC 불필요 |
| 3D 다중 그레인 메모리 | 그레인별 그리드 + D11 경고·동의(하드 캡 없음) + 스택용 거친 복셀 기본값 |
| .ric 속성명 드리프트 | `_ric_raw` passthrough + Phase 3에서 핀 클론 기준 전사 후 매핑 확정 |
| GPLv3 | D8: 블랙박스 하니스, 코드 복사 금지, 데이터 값만, README 크레딧 |
| erosive OFF 기본 전환의 결과 변화 | 1.3에서 정량화+USER 게이트; legacy+ON 조합으로 종전 재현 보장 |
| GUI 재작성 회귀 | 5.1/5.2 분할; payload 키 append-only; 스레딩 re-arm 패턴 원형 보존 |

## 8. 실행 세션 공통 규칙 (binding)
- 1 Step = 1 커밋, 파일 경로 명시 스테이징(절대 `git add test1/` 통짜 금지 — venv gitignore 공백).
- git: `C:\Users\livde\AppData\Local\GitHubDesktop\app-3.6.2\resources\app\git\cmd\git.exe`.
- PowerShell 5.1: `&&` 금지; 멀티라인 커밋 메시지는 `@'...'@` here-string(닫는 `'@` 0열), 내부 큰따옴표 금지.
- 레거시 `d:\vibecoding\src\rocket_sim\` 및 `levelset.py` numba 커널 불가침;
  `geometry.py` marching-cubes 파이프라인·`quasi1d.py` 내부는 파라미터 pass-through만(7.3 `g_inlet`이 유일 예외).
- 물리 변경 스텝은 코딩 전 예상 편차를 수치로 선언, 커밋 메시지에 실측 기재.
- 매 USER 게이트에서 MASTER_PLAN.md 상태표 + 메모리 갱신. Level Set 부호 규약: φ>0 = 고체.
- 환경: venv = **Python 3.14.6** (`test1\venv\Scripts\python.exe`), PYTHONPATH=`test1\src`,
  offscreen에서 VTK 크래시(GUI 스모크는 네이티브 무이벤트루프), NumPy 2.x(`np.trapezoid`).
