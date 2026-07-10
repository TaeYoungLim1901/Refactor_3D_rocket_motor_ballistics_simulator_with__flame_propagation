# openMotor 패리티 보고서 (Step 4.2 / 4.3)

> 기준: `reilleya/openMotor` staging `0dfb3f1`, 전정밀도 골든
> `tests/golden/openmotor/*.csv` (`tools/openmotor_compare/gen_golden.py`).
> 우리 쪽은 `sim0d.run_0d`, openMotor 충실 모드(`cstar_eff = cd = 1.0`).
> 재현: `pytest test1/tests/test_sim0d_parity.py`.

## 1. 해석 형상 (closed form) — 반올림 오차

`Pc`·`F`는 각자의 **피크로 정규화**한 최대 절대편차. `Δ역적`은 양쪽을 같은
사다리꼴 규칙으로 적분해 비교(openMotor 자신의 `getImpulse`는 우측 리만 합).

| case | 샘플 (ours/om) | max ΔPc | max ΔF | Δ역적 | Δ연소시간 |
|---|---|---|---|---|---|
| bates_single | 67 / 67 | 8.5e-16 | 7.1e-16 | −2.2e-16 | 0 |
| bates_stack3 | 67 / 67 | 1.1e-15 | 1.1e-15 | 0 | 0 |
| bates_inhibited_both | 82 / 82 | 4.4e-16 | 3.8e-16 | +2.2e-16 | 0 |
| bates_kndx_tab_crossing | 41 / 41 | 1.3e-15 | 1.2e-15 | +2.2e-16 | 0 |
| rodtube | 39 / 39 | 1.0e-15 | 6.3e-16 | −6.7e-16 | 0 |
| endburner | 316 / 316 | 2.6e-16 | 4.3e-16 | +3.8e-15 | 0 |

계획 허용치 (Pc 0.5% / 역적 0.5% / 연소시간 1스텝)를 13자릿수 넘겨 만족.
`kn`, `regression`, `web`도 같은 수준으로 일치한다.

**per-grain massFlux 체인**: openMotor 자신의 `regression`·`massFlow` 열로
우리 `peak_mass_flux`를 구동하면 3단 BATES 스택에서 최대 상대오차 **1.6e-14**.
(우리 `massFlow`는 openMotor와 달리 한 샘플 지연이 없으므로, 체인 공식만 분리해
검증한 것이다 — §4 참조.)

## 2. 맵 형상 (FMM) — 반올림에 도달하지 않으며, 도달해서도 안 된다

| case | 샘플 | ΔKn (t=0) | Pc RMS (전체) | Δ역적 | Δ연소시간 |
|---|---|---|---|---|---|
| finocyl | 62 / 61 | −3.67% | 12.21% | +1.60% | +1.67% (1스텝) |
| moon | 104 / 104 | −2.60% | 9.19% | +1.25% | 0 |
| cslot | 114 / 114 | +0.46% | 5.34% | +1.08% | 0 |

Star는 파라미터화가 근본적으로 달라(openMotor: pointLength/pointWidth, 우리:
밸리/팁 반경 + 필렛) **비교할 모터 자체가 없다** (`fileio/ric.py` 참조).

### 왜 벌어지는가 — 그리고 누가 맞는가

세 가지 원인이 있고, 전부 openMotor 쪽 근사다.

1. **씨앗(seed).** openMotor의 `FmmGrain`은 불리언 픽셀 코어맵에서 skfmm을
   시작한다. 등위면이 픽셀 계단이 되어 $A_b(0)$가 과다하다.
2. **`faceArea` savgol 평활.** `savgol_filter(faceArea, 31, 5)`를 거친 값을
   보간해 쓴다. 우리는 원시 복셀 카운트를 쓴다.
3. **OD에서 3픽셀 컷 (지배적).** `mathlib/_find_perimeter_cy.pyx`는 맵 중심에서
   `shape/2 - 3` px보다 먼 사각형을 건너뛴다. 전선이 케이스 벽에 **접선으로**
   닿으면 이 규칙이 남은 연소면의 O(1) 비율을 지워버린다.

**해석해가 판정한다.** Moon burner는 모든 web에서 닫힌 해가 존재한다: web $w$의
포트는 중심 오프셋에 반지름 $r_c + w$인 원을 OD로 자른 것이므로, 연소 둘레는 그
원의 OD 내부 호이고 면적은 OD 원판에서 렌즈 면적을 뺀 것이다.

| $w$ [mm] | 해석해 $P$ | 우리 맵 | openMotor |
|---|---|---|---|
| 0.00 | 0.062832 | +0.02% | (Ab 기준 +2.68%) |
| 15.28 | 0.105112 | −0.04% | — |
| 26.04 | 0.046056 | +0.04% | — |
| 27.27 | 0.028646 | +0.42% | (Ab 기준 −23.68%) |

C grain의 초기 둘레도 닫힌 해가 있다($2\sqrt{R^2 - (w_s/2)^2} + w_s$):
해석해 0.067464 m, **우리 맵 −0.13%**, openMotor $A_b$ 기준 −0.54%.
D grain의 초기 둘레(현)도 **−0.08%**.

추가로, 우리 맵은 외부 기준 없이도 **coarea 항등식** $dA_{face}/dw = -P_{core}(w)$을
6개 형상 전부에서 만족한다(≤0.9%). 3픽셀 컷을 쓰면 케이스 벽에 닿는 형상마다
2.4~12.7% 위반한다. `tests/test_regression2d.py`가 둘 다 고정한다.

### 계획서 허용오차의 정정

MASTER_PLAN 4.3은 맵 형상에 "Pc RMS 2%, 피크 2%"를 요구했다. **이 목표는 정확한
구현과 양립하지 않는다.** openMotor가 케이스 접선 구간에서 연소면을 지우므로,
2% 안에 들어가려면 우리도 같은 양을 지워야 한다. 대신 다음을 고정한다:

- **역적 ≤2%**, **연소시간 ≤1 스텝** (실측 1.08~1.60%, 0~1스텝) — 설계자가 읽는 값.
- **초기 구간 Pc**: moon/finocyl ≤0.6%, cslot ≤1.5%
  (C grain의 슬롯 벽은 **첫 샘플부터** 케이스에서 끝나므로 openMotor의 컷이
  즉시 작용한다. 우리 초기 둘레는 해석해 대비 −0.13%다.)
- **후반 발산의 방향과 원인**: moon의 마지막 샘플에서 우리 Kn이 openMotor보다
  **높고**, 그 Kn이 해석해와 맞는다.

## 3. `t = 0` 샘플

openMotor의 $K_n(0)$은 마스크 씨앗 때문에 moon +2.68%, finocyl +3.7% 과다이고,
$P_c \propto K_n^{1/(1-n)}$가 이를 −5.4%(우리 기준)로 증폭한다. cslot은 씨앗 과다
(+)와 3픽셀 컷(−)이 상쇄해 +0.46%만 남는다. 파서티 비교에서 샘플 0은 제외하고,
대신 해석해 대비 정확도를 `test_regression2d.py`가 직접 고정한다.

## 4. 의도적 이탈 (보고 전용, 압력·추력·후퇴에 무영향)

1. **`mass` 채널 지연.** openMotor는 샘플 $k$에 $\rho V(\text{reg}[k-1])$을 기록한다
   (골든에서 8자리 확인). 우리는 $\rho V(\text{reg}[k])$를 기록하므로 `massFlow`,
   `massFlux`도 지연이 없다. 챔버 폐합이 질량을 전혀 읽지 않으므로 `kn`, `pressure`,
   `force`, `regression`, `web`은 영향이 없다. 골든의 질량 열과 비교할 때는 **한 샘플
   시프트**한다.
2. **`machNumber` 채널 없음.** openMotor는 그레인·스텝마다 Newton 반복으로 구해
   경고만 낸다.
3. **Conical의 소각 근사는 의도적으로 계승했다** — `docs/openmotor_notes.md` §6.
   고치면 패리티가 조용히 깨진다. (골든 10종에 conical은 없다.)
