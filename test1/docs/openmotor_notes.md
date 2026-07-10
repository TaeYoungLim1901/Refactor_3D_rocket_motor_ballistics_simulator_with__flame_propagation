# openMotor 소스 전사 노트 (Step 3.1)

> 근거: `reilleya/openMotor`, branch `staging`, commit
> **`0dfb3f1dd4f843499c7f71dc85a3dfde5dd15c6a`** (2026-07-07).
> `tools/openmotor_compare/PINNED_COMMIT.txt`가 이 해시를 핀으로 잡는다.
> 이 문서의 모든 수치·이름은 웹이 아니라 **디스크의 클론에서 직접 읽었다.**
> openMotor는 GPLv3다. 우리는 **데이터 값**만 취하고 수식은 재구현하며, 클론은
> gitignored 블랙박스 비교 대상으로만 구동한다 (MASTER_PLAN D8).

## 0. 하니스 실행

```powershell
d:\vibecoding\test1\tools\openmotor_compare\clone.ps1          # 클론 + 핀 + shim
d:\vibecoding\test1\venv\Scripts\python.exe `
    d:\vibecoding\test1\tools\openmotor_compare\gen_golden.py  # 골든 10종 재생성
```

**계획서에서 이탈한 두 가지** (둘 다 실측 후 결정):

1. **`setup_venv.ps1`(py3.12)는 만들지 않았다.** motorlib의 런타임 의존성은
   numpy / scipy / scikit-fmm / scikit-image / PyYAML뿐이고 (PyQt는 `uilib`만
   쓴다 — `motorlib`, `mathlib`는 Qt-free임을 import로 확인), 이 전부가 이미
   test1 venv(py3.14.6)에 있다. 이 머신에 py3.12는 존재하지 않는다(3.13/3.14뿐).
   별도 venv는 순수한 중복이므로 만들지 않았다.

2. **`mathlib._find_perimeter_cy`는 Cython 확장이고, 이 머신에 MSVC toolchain이
   없다.** `motorlib/grains/bates.py`가 모듈 최상단에서 `import mathlib`를 하므로
   **빌드 없이는 `import motorlib` 자체가 실패한다.** 계획서의 "의존성은 순수
   파이썬 패키지뿐" 전제는 틀렸다.
   → `tools/openmotor_compare/shim/_find_perimeter_cy.py`에 `.pyx`를 **음역
   (transliteration)** 해 넣고, `clone.ps1`이 클론에 복사한다.

   **shim은 skimage 위임이 아니다.** `_get_perimeter`는 skimage의
   `_get_contour_segments`와 marching squares 코어는 같지만 두 가지가 다르며,
   이 차이가 답을 4배 바꾼다:
   - 맵 중심에서 `shape/2 - 3` px보다 먼 사각형은 **건너뛴다**
     (`returning_contours=False`일 때만). 이것이 그레인 **OD 마스크 경계**가
     연소 코어 둘레로 계수되지 않게 하는 유일한 장치다. skimage에 위임하고
     마스크를 손으로 씌우면 재현되지 않는다.
   - 루프 범위가 `range(3, shape-4)`라 테두리 3~4 px를 무시한다.

   검증 (offset=0 Moon Burner = BATES, 해석 원둘레 $\pi d_{core}$ 대비):

   | regression | shim 둘레 | 해석해 | 오차 |
   |---|---|---|---|
   | 0.0 mm | 0.065996 m | 0.062832 m | +5.04% |
   | 1.0 mm | 0.069219 m | 0.069115 m | +0.15% |
   | 5.0 mm | 0.094279 m | 0.094248 m | +0.03% |
   | 10.0 mm | 0.125692 m | 0.125664 m | +0.02% |

   reg=0의 +5%는 shim의 결함이 아니라 **openMotor 고유의 level-0 축퇴**다:
   `regressionMap`은 코어 전체가 정확히 0이므로 level 0의 등고선이 픽셀 계단을
   탄다. `.pyx`도 똑같이 그렇게 한다. 회귀가 한 셀만 진행되면 사라진다.

## 1. 상수 (`motorlib/constants.py`) — 계획서 정정 ①

```python
gasConstant      = 8314.462618   # J/(kmol*K)   <-- CODATA. 8314.0 아님!
standardGravity  = 9.80665
atmosphericPressure = 101325
maximumRefLength = 24.6 ; maximumRefDiameter = 6.6
```

MASTER_PLAN §4와 종전 `propellant.py`는 "openMotor는 절단값 8314를 쓴다"고
단정했으나 **사실과 반대다.** 즉 "openMotor와 일치시킨다"는 원래 의도를 지키려면
`R_UNIVERSAL = 8314.462618`이어야 한다.

실측 근거 (`bates_single` 골든의 `kn` → `pressure` 폐합을 우리 코드로 재계산):

| `R_UNIVERSAL` | openMotor 골든 대비 $\max |\Delta P_c| / P_c$ |
|---|---|
| 8314.0 | $5.851\times10^{-5}$ (계통 편차) |
| 8314.462618 | $3.459\times10^{-16}$ (반올림 한계) |

$c^* \propto \sqrt{R_u}$이므로 $\Delta c^*/c^* = 2.782\times10^{-5}$이고,
$P_c \propto c^{*\,1/(1-n)}$에서 $n=0.5245$ 탭이 이를 $2.10$배 증폭해 $5.85\times10^{-5}$가 된다.
→ **Step 3.2에서 정정 완료.** KNSB $c^*_{ideal}$ 885.127 → 885.152 m/s.

**3D 골든에는 거의 영향이 없다** — 오해하기 쉬운 지점이다. `tests/baseline_cases.py`는 Nakka가
아니라 **KNSB (legacy)** 프리셋을 쓰고, 그 탭의 $m = R_u/200$이므로 $R_u$가 바뀌어도
$r_{gas} = R_u/m$는 200으로 되돌아온다 — **1 ulp**만 어긋난다(200.00000000000003).
`c_star_ideal`는 아예 **비트 동일**하다. 그럼에도 3D 골든은 재생성해야 했는데, 그 1 ulp가
챔버 ODE에 들어가 75 매크로 스텝에 걸쳐 증폭되기 때문이다: peak Pc·총역적은 $10^{-6}$ 이내로
움직이지만 테일오프 추력의 개별 샘플은 최대 $9.5\times10^{-4}$까지 벌어진다. 솔버는 결정론적이다
(같은 코드 2회 실행이 비트 동일). **골든 diff의 크기를 물리 변화의 크기로 읽지 말 것.**

## 2. `MotorConfig` 기본값 (`uilib/defaults.py`) — 계획서 정정 ②

```python
'maxPressure':      1500 * 6895,     # 10342500 Pa
'maxMassFlux':      2 / 0.001422,    # 1406.4697609001405 (1406.5도 1408.7도 아님)
'maxMachNumber':    0.7,
'minPortThroat':    2,
'burnoutWebThres':  0.001 / 39.37,   # 2.5400050800101604e-05 m
'burnoutThrustThres': 0.1,           # PERCENT
'timestep':         0.03,
'ambPressure':      101325,
'mapDim':           750,
'sepPressureRatio': 0.4,             # Summerfield
'flowSeparationWarnPercent': 0.05,
'igniterPressure':  150 * 6895,      # deprecated: 마이그레이션 전용
```

- **`burnoutWebThres`는 0.001 **inch** = 2.54e-5 m다.** 계획서 D2/§4와
  `motor.SimSettings`가 적어둔 `2.54e-4`("0.01 inch")는 **10배 오류**였다.
  burnout 판정 기준이므로 Phase 4 parity에 직접 영향을 준다. 수정함.
- `igniterPressure`는 **0.4.0 → 0.5.0 마이그레이션에서 모터 config에서 삭제**
  되었다(`migrateMotor_0_4_0_to_0_5_0`). 지금은 preferences에만 남는다.
  → `.ric` export에서 제거함. 우리 `SimSettings.igniter_pressure`는 설계 검사
  seed로만 남긴다.
- `MotorConfig.props`에 **실제로 있는 키 11개**가 `.ric`의 `config` 블록이 된다.
  `maxMachNumber` / `sepPressureRatio` / `flowSeparationWarnPercent`는 우리
  `_CONFIG_MAP`에 없었다 → 추가함.

### `properties.py`의 두 가지 함정
- `FloatProperty.__init__`은 `self.value = minValue`로 시작한다. **설정되지 않은
  프로퍼티는 0이나 합리적 기본값이 아니라 "최솟값"이다.**
- `setValue`는 범위를 벗어난 값을 **조용히 무시한다**(예외도, 클램프도 없다).
- `PropertyCollection.setProperties`는 **모르는 키를 조용히 건너뛴다.**

세 가지가 겹치면: `config` 블록에서 `maxMachNumber`를 빠뜨린 `.ric`을 openMotor가
읽으면 `maxMachNumber = 0`이 되어 모든 런이 Mach 경고를 낸다. **export는 완전해야
한다.** `tests/test_ric_io.py::test_export_writes_every_config_key_openmotor_reads`가
이를 고정한다.

## 3. 시뮬레이션 루프 의미론 (`Motor.runSimulation`) — D2의 근거

**explicit Euler, 고정 `dTime`, 자유 체적 없음.** 매 스텝:

1. **후퇴량**: `reg = dTime * propellant.getBurnRate(pressure.getLast())`
   — **직전 스텝의 압력**으로, **모든 그레인에 동일하게** 계산한다. 그레인별
   압력 없음. `getWebLeft(reg_i) > burnoutWebThres`인 그레인에만 적용한다
   (판정은 **후퇴 적용 전**의 web으로).
2. **Kn**: $K_n = A_b / A_t(d_{throat})$, 이때
   `calcBurningSurfaceArea`는 `Ab_i * int(isWebLeft_i)` — **연소 종료된 그레인은
   Ab에 0으로 기여**한다.
3. **압력**: `getPressureFromKn(kn)` — ODE가 아니라 대수 폐합.
   각 탭에 대해 $P = (K_n \rho_p a\, c^*)^{1/(1-n)}$를 풀고, 그 $P$가 **그 탭의
   구간 안에 들어오는** 탭을 채택한다(자기 무모순 해). 어느 탭도 성립하지 않으면
   구간 경계까지의 오차가 최소인 탭의 값을 쓴다. 최저/최고 탭은 바깥쪽으로 열려
   있다(`minTabPressure == getMinimumValidPressure()`이면 상한만 검사).
   **c\* 효율(η)은 압력 폐합에 등장하지 않는다.** openMotor에는 없는 개념이다.
4. **추력**: $F = C_{f,adj}\, A_t\, P_c$, `max(F, 0)`.
   $\gamma$는 `getCombustionProperties(P_c)`의 탭에서 온다.
5. **노즐 침식/슬래그**: $\Delta d = \Delta t\,(2 e_c P_c - 2 s_c / P_c)$.

### 첫 샘플 (t = 0)
`time=0`, `kn=calcKN(0,0)`, `pressure=calcIdealPressure(0,0)`, **`force=0`**,
`mass=[ρV_i(0)]`, `massFlow=massFlux=regression=machNumber=0`, `web=[web_i(0)]`,
`exitPressure=0`, `dThroat=0`. 즉 **t=0의 추력은 압력과 무관하게 0**이다.

### 종료 조건
```python
def shouldContinueSim(self, thrustThres):
    if len(time) == 1: return True
    return force.getLast() > thrustThres * 0.01 * force.getMax()
```
`burnoutThrustThres`가 %이므로 기본 0.1 → **피크 추력의 0.1%**. web burnout은
그레인별 후퇴를 멈출 뿐 루프를 끝내지 않는다.

### `mass` 채널은 `regression`보다 **한 스텝 늦다** (실측 확인)
```python
perGrainMass[gid] = grain.getVolumeAtRegression(perGrainReg[gid]) * density  # 증가 전
...
perGrainReg[gid] += reg                                                       # 그 다음 증가
```
따라서 `mass[k] = ρ·V(reg[k-1])`이고, `regression[k] = reg[k]`이다.
`bates_single` 골든에서 8자리까지 확인했다. 귀결:
- `massFlow[k] = (mass[k-1] - mass[k]) / Δt = ρ(V(reg[k-2]) - V(reg[k-1]))/Δt`
- **`massFlow[1] = 0`이 정확히 0이다** (골든에서 확인). `massFlux`는 이번 스텝의
  `reg`를 쓰므로 지연되지 않는다 — 두 채널은 서로 정합하지 않는다.
- `perGrainMass`는 루프 시작 시 `[0]*n`으로 초기화되고 연소 종료된 그레인에는
  다시 채워지지 않으므로, **연소 종료된 그레인의 `mass`는 0으로 보고된다.**
  (골든 10종에서는 추력 임계가 먼저 걸려 이 경로가 발동하지 않았다 — 잠재 동작
  으로만 기록한다. web이 마지막 샘플에서 음수가 되는 것은 정상이다.)

### 임펄스와 등급
`getImpulse`는 사다리꼴이 아니라 **오른쪽 리만 합** $\sum F_k (t_k - t_{k-1})$이다.
`getISP`는 `getPropellantMass()` = `sum(mass[0])` = **장전 질량**으로 나눈다.
`getAverageForce() < burnoutThrustThres` 비교는 N과 %를 비교하는 openMotor의 단위
혼동이지만, "추력이 아예 안 났는가" 검사라 실해는 없다.

## 4. 추진제 (`motorlib/propellant.py`)

- `getCombustionProperties(P)`: `minP < P < maxP` **엄격 부등호**. 어느 탭에도
  안 들어오면 **양 끝점까지의 거리**가 최소인 탭. 순회 중 `<` 비교라 **동점이면
  먼저 만난(=낮은) 탭**이 이긴다. → 우리 `Propellant.get_tab`과 동치임을
  `tests/test_propellant.py`가 고정.
- `getCStar(P)` $= \sqrt{\gamma R_u T_0 / M} \big/ \big(\gamma \sqrt{(2/(\gamma+1))^{(\gamma+1)/(\gamma-1)}}\big)$,
  $M$은 **g/mol**, $R_u$는 위 8314.462618. c\* 효율은 없다.
- `getPressureErrors(P)`: 탭 밖이면 WARNING (`Chamber pressure deviated...`).

**우리 `propellant.py`가 openMotor의 20종과 마지막 비트까지 일치함을 확인했다**
(밀도·5개 탭 × (minP,maxP,a,n,k,t,m) 전수 비교, 불일치 0건).
웹 조사가 어긋났던 MIT 값은 클론이 확정한다: Cherry Limeade ρ=**1670**, T₀=**2800**;
Ocean Water ρ=**1650**, T₀=**2600** (1680 / 3500이 아니다).
계획서는 "MIT/RCS **16종**"이라 했으나 실제는 MIT 2 + RCS **15** = **17종**이며,
내장 총 20종이다.

골든이 이미 증명하는 것 (`tests/test_openmotor_goldens.py`):

$$\text{reg}[k] - \text{reg}[k-1] = \Delta t \cdot a(P[k-1])\, P[k-1]^{\,n(P[k-1])}$$

우리 `Propellant.burn_rate`가 10종 전부에서 이를 **상대오차 1e-15** 이내로 재현한다.
이 한 줄이 (a) 탭 데이터 전사, (b) 탭 선택 규칙, (c) 직전-스텝-압력 규약을
동시에 고정한다.

## 5. 노즐 (`motorlib/nozzle.py`)

$$C_{f,adj} = \eta_{div}\,\eta_{throat}\,\eta_{nozzle}\,\big(\eta_{skin} C_{f,ideal} + (1 - \eta_{skin})\big)$$

- $\eta_{div} = (1 + \cos\theta_{div})/2$
- $\eta_{throat} = 0.95$ if $L_t/d_t > 0.45$ else $0.99 - 0.0333\,L_t/d_t$
- $\eta_{skin} = 0.99$ (상수)
- $\eta_{nozzle}$ = 사용자 `efficiency`
- $C_{f,ideal} = \sqrt{\frac{2\gamma^2}{\gamma-1}\left(\frac{2}{\gamma+1}\right)^{\frac{\gamma+1}{\gamma-1}}\left[1 - \left(\frac{P_e}{P_c}\right)^{\frac{\gamma-1}{\gamma}}\right]} + \frac{(P_e - P_{amb})A_e}{A_t P_c}$
- $P_e$는 `fsolve`로 $\varepsilon^{-1} = f(\gamma, P_e/P_c)$를 푼다. 초기 추정 0.
  $P_c = 0$이면 $C_f = 0$.
- `convAngle`은 프로퍼티로만 존재하고 **물리에 쓰이지 않는다.**

## 6. 그레인 — `geomName`과 프로퍼티 (클론 `Grain.props` 실측 덤프)

| `geomName` | properties |
|---|---|
| `BATES` | diameter, length, inhibitedEnds, coreDiameter |
| `End Burner` | diameter, length  **(inhibitedEnds 없음)** |
| `Conical` | diameter, length, forwardCoreDiameter, aftCoreDiameter, inhibitedEnds |
| `Finocyl` | diameter, length, inhibitedEnds, numFins, finWidth, finLength, coreDiameter, **invertedFins** |
| `Moon Burner` | diameter, length, inhibitedEnds, coreOffset, coreDiameter |
| `Star Grain` | diameter, length, inhibitedEnds, numPoints, pointLength, pointWidth |
| `X Core` | diameter, length, inhibitedEnds, slotWidth, slotLength |
| `C Grain` | diameter, length, inhibitedEnds, slotWidth, slotOffset |
| `D Grain` | diameter, length, inhibitedEnds, slotOffset |
| `Rod and Tube` | diameter, length, inhibitedEnds, coreDiameter, rodDiameter, **supportDiameter** |
| `Custom Grain` | diameter, length, inhibitedEnds, points, dxfUnit |

### `fileio/ric.py` 정정 — 계획서 정정 ③ (전부 조사 기반 추정이 틀린 것)

| 항목 | 종전(추정) | 소스 |
|---|---|---|
| `RIC_VERSION` | `(0,4,0)` | `(0,6,2)` = `uilib.fileIO.appVersion` |
| cgrain 타입명 | `"C Slot"` | `"C Grain"` |
| star 타입명 | `"Star"` | `"Star Grain"` |
| config에 `igniterPressure` | export함 | 삭제된 키 |
| config 누락 | — | maxMachNumber, sepPressureRatio, flowSeparationWarnPercent |
| rodtube | — | `supportDiameter` |
| finocyl | — | `invertedFins` |

`RIC_VERSION`이 `(0,4,0)`이었기 때문에 **오늘 openMotor가 쓴 파일을 "미래 버전"
이라며 거부**하고 있었다. 파일은 포맷 버전이 아니라 **앱 버전**을 기록한다.

`supportDiameter`(중공 로드의 내부 지지관)와 `invertedFins`(코어 벽에서 안쪽으로
자라는 핀)는 매핑 누락이 아니라 **우리 형상 모델에 없는 기능**이다. 추측 금지
원칙대로: export는 우리 형상과 같아지는 값(0.0 / False)을 쓰고, import는 그 외의
값을 만나면 **거부**한다 (`_FIXED_PROPERTIES`).

### `PerforatedGrain` 규약
- `inhibitedEnds ∈ {Neither, Top, Bottom, Both}`; `getEndPositions`가 노출 면을 결정.
- $A_b(w) = P_{core}(w)\,L_{reg}(w) + e\,A_{face}(w)$, $e$ = 노출 면 수 ∈ {0,1,2}.
- $V(w) = A_{face}(w)\, L_{reg}(w)$, $A_{port}(w) = \frac{\pi}{4}D^2 - A_{face}(w)$.
- `getWebLeft` $= \min(L_{reg}, w_{wall} - w)$, `Both`이면 $w_{wall} - w$만.
  **web은 마지막 스텝에서 음수가 된다** — 클램프하지 않는다. `EndBurningGrain`도 마찬가지
  ($L - w$, 음수 허용). 연소종료 판정이 `web_left > burnout_web_thres`이므로, 여기서 0으로
  클램프하면 **그레인이 후퇴를 멈추는 스텝이 조용히 바뀐다.**
  (Step 4.2에서 실제로 밟은 함정: `endburner` 골든의 마지막 샘플 web은 $-2.2\times10^{-4}$ m다.
  면적·체적을 계산하는 `regressed_length`는 반대로 **반드시** 0에서 클램프해야 한다 — 둘은 다른 양이다.)
- `FmmGrain`: `mapDim` 픽셀 정사각 맵, `skfmm.distance(masked, dx=1/mapDim) * 2`.
  `faceArea`는 `savgol_filter(faceArea, 31, 5)`로 **평활한 뒤** `interp1d`로 보간
  한다 — 즉 $A_{face}$는 원시 픽셀 카운트가 아니다 (Phase 4.1 맵 비교 시 주의).
- `wallWeb = unNormalize(max(regressionMap))`.

### `End Burner`
- `Grain`을 직접 상속 → `inhibitedEnds` **없음**, `getPortArea` → `None`,
  `getMassFlux` → **0**.
- $A_b = \frac{\pi}{4}D^2$ (상수), $V = \frac{\pi}{4}D^2 (L - w)$, `getWebLeft` $= L - w$.
- `Motor.runSimulation`은 **엔드버너가 그레인 0번이 아니면 ERROR**를 낸다
  ("End burning grains must be the forward-most grain").

### `Conical`
- 코어는 항상 frustum. `getFrustumInfo(w)`가 (forward D, aft D, length)를 준다.
  반각 $\alpha = \arctan\!\big((D_{maj} - D_{min}) / 2L\big)$는 후퇴에 불변.
  $D' = D + 2w\cos\alpha \mp 2w\tan\alpha$ (노출된 면 쪽에서 $\tan$ 항이 붙는다).
  대경단이 케이스에 닿으면 $D_{maj}$를 $D$로 클램프하고 길이를 각도 유지로 재계산.
- $A_b$ = frustum 측면적 + 노출 면적, $V$ = 외접 실린더 − frustum.
- `getPeakMassFlux`를 **오버라이드**해 forward/aft 양단 중 큰 값을 쓴다.

**⚠ openMotor Conical의 소각(small-angle) 근사 결함** (Step 4.1에서 발견).
반각 $\alpha$인 원뿔벽이 **수직으로** $w$만큼 후퇴하면, 고정 $z$에서의 코어 반경 증가는
$$\Delta r = \frac{w}{\cos\alpha} = w\sec\alpha$$
이다 (벽의 법선이 $(-\sin\alpha, \cos\alpha)$이므로 벽이 $\Delta z = -w\sin\alpha$만큼도 이동하고,
$r_{new}(z) = r_{old}(z + w\sin\alpha) + w\cos\alpha = r_{old}(z) + w(\sin\alpha\tan\alpha + \cos\alpha)$).
openMotor는 대신 $\Delta r = w\cos\alpha$를 쓴다. 두 값은 $O(\alpha^2)$까지만 일치하므로 그레인이
**면적 정합적이지 않다**: $|dV/dw + A_b| / A_b$가 정확히 $\sin^2\alpha$만큼 남는다.

| 반각 $\alpha$ | 0.286° | 1.146° | 3.434° | 6.843° | 11.310° |
|---|---|---|---|---|---|
| $\sin^2\alpha$ | 2.0e-5 | 4.0e-4 | 3.59e-3 | 1.42e-2 | 3.85e-2 |
| 실측 $|dV/dw+A_b|/A_b$ | 2.0e-5 | 3.0e-4 | 2.82e-3 | 1.23e-2 | 3.22e-2 |

다른 모든 그레인은 이 항등식을 1e-11 이내로 만족한다. `regression2d.ConicalRegression`은 이 근사를
**의도적으로 계승**한다(핀 클론 대비 $A_b$/$V$/`webLeft` 모두 3e-16 이내 일치). 고치면 패리티가 조용히
깨지므로, 고칠지 여부는 물리 판단이며 사용자 결정 사항이다.
`tests/test_regression2d.py::test_conical_inherits_openmotors_small_angle_approximation`이
"결함이 있고, $\sin^2\alpha$로 유계"임을 양쪽에서 고정한다.

### massFlux 정의 (`PerforatedGrain.getMassFlux`)
`getPeakMassFlux`는 `position = getEndPositions(reg)[1]` = **후단(aft face)**에서
평가한다. 그 지점에서
$$\dot m = \dot m_{in} + \frac{A_{face}(w{+}\Delta w)\,\Delta w\,\rho + \big(A_{port}(w{+}\Delta w) - A_{port}(w)\big)\,\ell_{core}\,\rho}{\Delta t},\qquad
G = \dot m / A_{port}(w + \Delta w)$$
- Top/Both 억제 시 `top` 항은 0이고 $\ell_{core}$ = position; 아니면
  $\ell_{core} = \text{position} - (\text{endPos}[0] + \Delta w)$.
- 상류 그레인의 $\dot m$이 `massFlow`로 누적되어 다음 그레인의 $\dot m_{in}$이 된다
  (Phase 4.3의 "massFlux 체인").

## 7. 골든 10종 (`tests/golden/openmotor/`)

`manifest.json`이 커밋 해시, 라이브러리 버전, 각 모터의 dict, 요약 통계,
`tabsVisited`를 담는다. CSV는 전 채널 × 전 샘플, `repr(float)` 전정밀도
(openMotor 자신의 `getCSV`는 소수 5자리로 반올림해 골든으로 못 쓴다).

각 노즐 목은 **피크 $P_c$가 추진제의 탭 구간 안에 들어오도록** 크기를 잡았다
($A_t \propto A_b$, `bates_single`의 peak Kn 440 → 7.23 MPa @ 6.18 mm 기준).
그러지 않으면 골든이 연소율 법칙이 아니라 openMotor의 **최근접 탭 외삽**을
시험하게 된다 — 첫 시도에서 `bates_stack3`가 23.2 MPa, `tabsVisited = []`였다.

| case | 그레인 | throat | 샘플 | t_b (s) | peak Pc (MPa) | I (N·s) | tabs |
|---|---|---|---|---|---|---|---|
| bates_single | BATES ×1 | 6.18 mm | 67 | 1.980 | 7.226 | 570.49 | 3,4 |
| bates_stack3 | BATES ×3 | 10.70 mm | 67 | 1.980 | 7.232 | 1722.30 | 3,4 |
| bates_inhibited_both | BATES, Both | 7.35 mm | 82 | 2.430 | 7.224 | 543.65 | 2,3,4 |
| rodtube | Rod and Tube | 8.09 mm | 39 | 1.140 | 7.229 | 412.42 | 2,3,4 |
| endburner | End Burner | 2.86 mm | 316 | 9.450 | 7.230 | 629.29 | 4 |
| bates_kndx_tab_crossing | BATES, KNDX | 7.76 mm | 41 | 1.200 | 8.997 | 701.24 | 3,4 |
| star_6pt | Star Grain | 7.86 mm | 63 | 1.860 | 7.231 | 541.46 | 0–4 |
| finocyl | Finocyl | 7.48 mm | 61 | 1.800 | 7.223 | 528.84 | 0–4 |
| moon | Moon Burner | 6.18 mm | 104 | 3.090 | 7.218 | 542.08 | 0–4 |
| cslot | C Grain | 6.18 mm | 114 | 3.390 | 5.932 | 554.00 | 0–3 |

`bates_kndx_tab_crossing`은 KNDX 탭 3(5.93–8.50 MPa)과 탭 4(8.50–11.20 MPa)를
가로지른다 — 탭 경계 통과 경로를 잠그는 유일한 케이스다.

## 8. Phase 4가 이 문서에서 가져간 것 (Step 4.2에서 소진됨)

1. ✅ `sim0d.run_0d`가 §3의 순서를 그대로 따른다: 직전 압력으로 후퇴 →
   burnout 마스크된 Ab → Kn → `pressure_from_kn` 자기무모순 탭 → Cf → 추력.
2. ✅ `burnout_web_thres = 2.54e-5 m`, 종료는 **피크 추력의 0.1%**.
3. ✅ 첫 샘플의 `force = 0`.
4. ✅ `mass` 채널의 **한 스텝 지연**은 재현하지 **않기로** 했다. 챔버 폐합이 질량을
   전혀 읽지 않으므로 Kn/Pc/F/regression/web에는 영향이 없고, 알려진 보고 결함을
   우리 도구에 이식할 이유가 없다. 골든의 `mass`/`massFlow`/`massFlux` 열과
   비교할 때는 **한 샘플 시프트**한다
   (`tests/test_sim0d_parity.py::test_openmotors_mass_channel_lags_ours_by_exactly_one_sample`).
5. ⚠ `FmmGrain.faceArea`는 savgol 평활을 거친다. 우리 맵은 그러지 않는다.
   맵 형상(star/finocyl/moon/C)의 4.3 허용오차에는 이 평활 차이 **와**, 우리가
   정확한 포트 경계에서 skfmm을 시작하는 반면 openMotor는 불리언 픽셀 마스크에서
   시작한다는 차이가 함께 들어간다. 후자는 w≈0에서 openMotor 쪽이 약 +5% 크다.
   **맵 형상에서 반올림 수준의 일치는 기대해서도, 추구해서도 안 된다.**
6. ✅ `convAngle`은 무시했다 (openMotor도 안 쓴다).

**결과 (Step 4.2)**: 해석 형상 6종(BATES 3종 + KNDX 탭 통과 + Rod&Tube + End Burner)에서
샘플 수·연소시간이 정확히 같고, Pc/추력/Kn/regression/web이 **반올림 오차(≈1e-15)** 내로 일치한다.
공식이 아니라 이산화까지 복제한 결과다. `machNumber` 채널만 구현하지 않았다(경고 전용).
