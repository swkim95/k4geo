# IDEA_o3_v01 지오메트리/시뮬레이션 작업 기록 (2026-09-08 ~ 2026-09-23)

이 문서는 `IDEA_o3_v01`(fiber dual-readout calorimeter + crystal ECAL) 지오메트리 추가와
그 시뮬레이션 검증 과정에서 있었던 작업/이슈/결정을 정리합니다. **Condor job 제출
인프라(watchdog, 블랙리스트, submit file, DAG 등)는 별개의 기술적 주제라 이 문서에는
포함하지 않았습니다** — 그쪽은
[`example/condor/common/DIGI_PIPELINE_NOTES.md`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/condor/common/DIGI_PIPELINE_NOTES.md)와
`example/condor/README.md`를 참고하세요. Digi(재구성) 파이프라인의 알고리즘 버그 자체도
그 문서에 이미 상세히 정리되어 있어서, 이 문서의 섹션 8에는 요약과 링크만 남겼습니다.

## 목차
1. [o3 지오메트리 옵션 추가](#1-o3-지오메트리-옵션-추가)
2. [DRC 시뮬레이션 3가지 모드 검증](#2-drc-시뮬레이션-3가지-모드-검증)
3. [SiPM wafer sensitivity 이슈](#3-sipm-wafer-sensitivity-이슈)
4. [fastSim 출력 파일 손상 디버깅](#4-fastsim-출력-파일-손상-디버깅)
5. [o1_v03용 fastSim steering file](#5-o1_v03용-fastsim-steering-file)
6. [Physics 샘플 steering file 4종](#6-physics-샘플-steering-file-4종)
7. [Sim 레벨 분석 스크립트](#7-sim-레벨-분석-스크립트)
8. [Digi 파이프라인 (요약, 상세는 별도 문서)](#8-digi-파이프라인-요약-상세는-별도-문서)

---

## 1. o3 지오메트리 옵션 추가

k4geo repo(branch `geo_o3`)에 커밋 2개로 반영됨 (`git log`로 확인):

### 커밋 `958a3831`: "Add IDEA geometry option 3: Fiber-based DRC + crystal ECAL, ..."

새로 추가/수정된 파일:
- [`FCCee/IDEA/compact/IDEA_o3_v01/IDEA_o3_v01.xml`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/FCCee/IDEA/compact/IDEA_o3_v01/IDEA_o3_v01.xml),
  `DectDimensions_IDEA_o3_v01.xml`, `display.xml` — o1_v03의 fiber DRC(hadronic)와
  o2_v01 계열의 SCEPCal crystal ECAL(electromagnetic)을 한 지오메트리에 결합한 새 옵션.
- [`detector/include/CaloRegionFlags.h`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/detector/include/CaloRegionFlags.h)
  (신규): `caloRegionEnabled(description, constantName)` 헬퍼. barrel-only/endcap-only
  부분 빌드를 위한 **전역 XML 상수** 스위치(`calo_construct_barrel`/`calo_construct_endcap`)를
  찾아서, 상수가 아예 정의 안 되어 있으면(o1_v03/o1_v04/o2_v01처럼) `true`를 반환해서
  기본 동작(barrel+endcap 둘 다 빌드)을 유지함. 개별 `<detector>` XML 속성이 아니라
  전역 상수로 구현한 이유: `FiberDualReadoutCalo_o1_v01.xml`/`SCEPCal_o1_v01.xml`이
  여러 IDEA 옵션에서 공유되는 파일이라, 필수 XML 속성을 추가하면 그 파일을 쓰는 다른
  옵션들도 전부 그 속성을 정의해야 하는 부담이 생기기 때문.
- [`detector/calorimeter/dual-readout/src/DRconstructor.cpp`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/detector/calorimeter/dual-readout/src/DRconstructor.cpp)
  (+`.h`): `implementTowers()`에 `bool build` 파라미터를 추가해서, `false`일 때는
  타워를 하나도 배치하지 않고(`towerNo`는 시작값 유지) 세그멘테이션 북키핑만 "이 구역은
  채워짐(0개 타워로)"으로 일관되게 남김. `construct()`에서
  `k4geo::caloRegionEnabled(*fDescription, "calo_construct_barrel"/"calo_construct_endcap")`로
  barrel/endcap 각각의 `build` 값을 결정.
- [`detector/calorimeter/SCEPCal_MainLayer.cpp`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/detector/calorimeter/SCEPCal_MainLayer.cpp),
  `SCEPCal_TimingLayer.cpp`: 기존에 XML의 `construct` 속성(barrel/endcap 개별 On/Off)만
  보던 `CONSTRUCT_BARREL`/`CONSTRUCT_ENDCAP`/`CONSTRUCT_TLBARREL`/`CONSTRUCT_TLENDCAP`
  변수 계산에 `&& k4geo::caloRegionEnabled(...)`를 추가 — 즉 crystal ECAL(SCEPCal)과
  fiber DRC(DRconstructor) 양쪽 다 같은 전역 스위치 하나로 barrel-only/endcap-only를
  동시에 제어할 수 있게 됨. (커밋 메시지의 "only works for ECAL+HCAL, not affecting
  other systems"가 이 범위를 설명함 — Vertex/DCH/SiWrapper/Muon 등 다른 서브시스템은
  이 스위치의 영향을 받지 않음.)
- [`example/SteeringFile_IDEA_o3_v01.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o3_v01.py)
  초기 버전(이후 섹션 2에서 no-opt 전용으로 다듬어짐).

### 커밋 `c9731ab3`: "Update include order to match clang formatting"

위 커밋을 push한 직후 GitHub Actions의 pre-commit(clang-format) 단계에서 CI 실패.
`SCEPCal_MainLayer.cpp`/`SCEPCal_TimingLayer.cpp`에 새로 추가한
`#include "CaloRegionFlags.h"`가 clang-format이 기대하는 알파벳/그룹 순서를 어겨서
발생. `#include "CaloRegionFlags.h"`를 include 블록 맨 위로 옮겨서 해결 (해당 파일들
자체는 v00-24 이후 대규모로 리팩터링되어 있어서, 이번 작업에서 건드린 부분은 이 include
순서와 위 barrel/endcap 스위치 추가뿐).

---

## 2. DRC 시뮬레이션 3가지 모드 검증

Fiber dual-readout calorimeter(DRC)는 광섬유 안에서 생기는 optical photon을 얼마나
"제대로" 시뮬레이션하는지에 따라 3가지 모드로 나뉨. 코드 위치:
[`plugins/FiberDRCaloSDAction.cpp`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/plugins/FiberDRCaloSDAction.cpp)/`.h`
(sensitive detector action), [`plugins/DRCaloFastSimModel.cpp`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/plugins/DRCaloFastSimModel.cpp)/`.h`
(Geant4 fast-simulation model).

| 모드 | 메커니즘 | Sensitive detector | 관련 코드 |
|---|---|---|---|
| **no-opt**(기본, 가장 빠름) | `DRCaloSDAction`을 `skipScint=true`로 실행. Scintillation photon을 아예 만들지 않고, fiber에 들어온 에너지를 그대로 `<readout>_scint` 컬렉션에 합산. Cherenkov photon은 fiber copy-number 트릭으로 갯수만 셈 | 광섬유(core/clad) 자체 | `FiberDRCaloSDAction.cpp` L43 `skipScint=true`(기본값), L89 property 선언, L112/L140/L335에서 분기 |
| **fast sim** | Scintillation+Cherenkov 둘 다 실제 optical photon으로 생성하되, `Geant4DRCFiberModel`(Geant4 fast-sim model, `FastSimOpFiberRegion` region에 바인딩)이 전반사를 반복하며 살아남을 photon만 골라서 리드아웃 직전 위치/방향으로 순간이동시킴 | SiPM wafer | `DRCaloFastSimModel.cpp`, `DectDimensions_IDEA_o3_v01.xml`의 `<region name="FastSimOpFiberRegion"/>` |
| **full sim** | fast sim과 동일하지만 `Geant4DRCFiberModel`을 등록하지 않아서, 모든 optical photon을 전반사 스텝 하나하나까지 전부 Geant4로 추적 | SiPM wafer | fast sim과 동일 물리 설정, fast-sim model 등록 코드만 생략 |

### 오해 정정: 기존 o1_v03 레퍼런스 steering file 이름이 misleading함

`SteeringFile_IDEA_o1_v03_fullSim.py`라는 기존 파일은 이름과 달리 실제로는
**fast sim**(skipScint=false + `Geant4DRCFiberModel` 등록)이었음. 진짜 "매 photon을
전부 추적하는" full sim에 해당하는 기존 파일은 없었음. o3용 3개 파일을 새로 만들 때
이름과 실제 동작을 일치시킴.

### o3용 steering file 3종 (신규 작성, 미커밋)

- [`SteeringFile_IDEA_o3_v01.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o3_v01.py) —
  no-opt(기본). `SIM.action.mapActions["DRcalo"] = ("DRCaloSDAction", {"skipScint": "true"})`,
  `regexSensitiveDetector`로 fiber core/clad만 sensitive 지정,
  `IDEA_o3_v01.xml`(SiPM wafer `sensitive="false"`) 사용.
- [`SteeringFile_IDEA_o3_v01_fastSim.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o3_v01_fastSim.py) —
  `skipScint=false`, `Geant4ScintillationPhysics` 추가, `opt.BoundaryInvokeSD=True`,
  `setupDRCFastSim()`으로 `Geant4DRCFiberModel` 등록,
  `IDEA_o3_v01_opticalSiPM.xml`(SiPM wafer `sensitive="true"`, 섹션 3 참고) 사용.
- [`SteeringFile_IDEA_o3_v01_fullSim.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o3_v01_fullSim.py) —
  fastSim과 동일하나 `setupDRCFastSim()` 미등록 (모든 photon을 그대로 추적).
- `Geant4Output2EDM4hep_DRC` 커스텀 출력 플러그인도 세 파일 모두에 추가: DRC hit
  (`Geant4DRCalorimeter::Hit`, photon count+시간/파장 구조를 담음)은 표준 EDM4hep
  writer가 모르는 타입이라, k4geo 전용 writer를 등록해야 함.

---

## 3. SiPM wafer sensitivity 이슈

### 문제
공유 XML([`FiberDualReadoutCalo_o1_v01.xml`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/FCCee/IDEA/compact/IDEA_o1_v03/FiberDualReadoutCalo_o1_v01.xml))의
`<sipmWafer sensitive="false">`는 no-opt 모드(광섬유 자체가 sensitive)에는 맞지만,
fast/full sim 모드(SiPM wafer가 sensitive여야 함)에는 안 맞음. `sensitive` 속성은
DD4hep 지오메트리 빌드 시점에 고정되는 값이라 steering file에서 런타임에 바꿀 수 없음.

### 시도했다가 되돌린 접근
1. `CaloRegionFlags.h`/`DRconstructor.cpp`에 `FiberDRCalo_sipm_sensitive`라는 새 전역
   플래그를 추가하고, 이를 얇은 "overlay" compact XML(`DRC_SiPM_sensitive.xml`)로
   제어하려 시도 → `Cannot find a material referenced by name:Vacuum` 런타임 에러로
   실패 (overlay 파일 단독으로는 material 테이블이 없어서).
2. 사용자 판단: "steering file 레벨에서 해결이 안 되면, 굳이 C++/전역 상수 안 만들고
   그냥 XML을 하나 더 복제하는 게 더 간단하다" — 위 C++ 변경(`CaloRegionFlags.h`의
   해당 플래그, `DRconstructor.cpp`의 해당 분기)과 overlay XML 파일을 **전부 원복**.
   (barrel/endcap 빌드 스위치 자체는 섹션 1에서 설명한 것처럼 그대로 유지 — 이건
   되돌린 게 아니라 별개의, 이미 커밋된 기능.)

### 최종 해결: 지오메트리 XML 통째로 복제
- [`FCCee/IDEA/compact/IDEA_o3_v01/FiberDualReadoutCalo_o1_v01_opticalSiPM.xml`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/FCCee/IDEA/compact/IDEA_o3_v01/FiberDualReadoutCalo_o1_v01_opticalSiPM.xml) —
  원본 `IDEA_o1_v03/FiberDualReadoutCalo_o1_v01.xml`의 완전한 사본, 딱 한 줄만 다름:
  `<sipmWafer ... sensitive="false"/>` → `sensitive="true"`.
- [`FCCee/IDEA/compact/IDEA_o3_v01/IDEA_o3_v01_opticalSiPM.xml`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/FCCee/IDEA/compact/IDEA_o3_v01/IDEA_o3_v01_opticalSiPM.xml) —
  `IDEA_o3_v01.xml`의 완전한 사본, DRC `<include>`만 위 opticalSiPM 버전을 가리키도록 변경.
- [`FCCee/IDEA/compact/IDEA_o1_v03/IDEA_o1_v03_opticalSiPM.xml`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/FCCee/IDEA/compact/IDEA_o1_v03/IDEA_o1_v03_opticalSiPM.xml) —
  o1_v03도 동일한 문제가 있어서(fast/full sim을 o1에서도 테스트해야 했으므로) 같은
  방식으로 생성. DRC include는 새로 만들지 않고 위 o3용 opticalSiPM 파일을 그대로
  재사용(중복 방지).

---

## 4. fastSim 출력 파일 손상 디버깅

### 증상
fastSim smoke test가 `exit=0`으로 정상 종료했는데, 나온 ROOT 파일이 손상되어
`podio-dump`/재분석이 불가능했음 (`mu_fastSim.log` 참고).

### 원인 진단
Foreground에서 동일 명령 재현 시도 → ROOT/Cling의 dictionary autoload(특히
`libedm4hepDict.so`) 실패로 결론. CVMFS 접근이 일시적으로 불안정할 때(마운트 지연,
캐시 미스 등) 발생하는 **환경 문제**이지, 우리 코드/설정의 버그가 아님. 재시도하면
정상적으로 재현되지 않는 경우가 많아서(transient) 이 결론을 뒷받침함. (이후 세션에서
겪은 CVMFS-load/PermissionError/Input-output-error 계열 노드별 일시 장애와 같은
분류의 문제 — 상세 대응은 condor 문서 쪽 참고.)

### 결론
fastSim 자체의 시뮬레이션 로직은 정상. Condor 배치 실행 시에는
`example/condor/common/condor_watchdog.py`가 이런 환경 문제를 자동 감지/재시도하도록
구성됨(condor 관련이라 상세는 별도 문서).

---

## 5. o1_v03용 fastSim steering file

o3 작업과 병행해서, o1_v03(DRC only, crystal ECAL 없음)에도 fastSim 모드가 없었어서
[`SteeringFile_IDEA_o1_v03_fastSim.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o1_v03_fastSim.py)를
신규 작성. `SteeringFile_IDEA_o1_v03.py`(no-opt 베이스)를 복사해서 o3 fastSim과 동일한
패턴으로 수정: `IDEA_o1_v03_opticalSiPM.xml` 사용, `DRcalo` SD action을
`{"skipScint": "false"}`로, `regexSensitiveDetector` 제거(SiPM wafer가 sensitive이므로
불필요), `Geant4ScintillationPhysics`+`opt.BoundaryInvokeSD=True` 추가,
`setupDRCFastSim()` 등록.

---

## 6. Physics 샘플 steering file 4종

particle gun이 아니라 실제 물리 이벤트(`e+e- -> Z -> qqbar`, Pythia8, eCM=125GeV)를
HepMC 파일로 입력받는 시뮬레이션을 위해, 기존 gun 기반 steering file 4개
(o1/o3 × noOpt/fastSim)를 복사해서 만든 물리 샘플 전용 버전:

- [`SteeringFile_IDEA_o1_v03_Physics.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o1_v03_Physics.py)
- [`SteeringFile_IDEA_o1_v03_fastSim_Physics.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o1_v03_fastSim_Physics.py)
- [`SteeringFile_IDEA_o3_v01_Physics.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o3_v01_Physics.py)
- [`SteeringFile_IDEA_o3_v01_fastSim_Physics.py`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/SteeringFile_IDEA_o3_v01_fastSim_Physics.py)

각 파일은 대응하는 gun 기반 버전과 **`SIM.enableGun = False`만 다름** — 이벤트는
`ddsim`의 `-I`/`--inputFiles` CLI 옵션으로 넘긴 HepMC 파일에서 읽힘. `qqbar`(light
quark) 프로세스를 먼저 선택한 이유는 트래킹이 상대적으로 덜 까다롭기 때문(DY 프로세스는
추후 검토 대상으로 보류).

---

## 7. Sim 레벨 분석 스크립트

`example/analysis/`에 순수 파이썬(컴파일 불필요) 분석 스크립트 작성:

- `common_drc.py`: 공용 유틸리티. `GridDRcalo_k4geo` 세그멘테이션을 **CVMFS stable
  빌드에서 명시적으로 로드** — 우리 로컬 k4geo 빌드(branch `geo_o3`)의 클래스 멤버
  레이아웃(포인터→값 변경, PR #603)이 cppyy의 JIT 파싱 레이아웃과 안 맞아서 인터프리터
  종료 시점에 heap corruption(`malloc(): unsorted double linked list corrupted`)을
  일으키는 걸 확인했기 때문. `IsCerenkov`/`numEta`/`numPhi`/`x`/`y`처럼 이 레이아웃
  변경과 무관한 메서드들만 쓰므로, stable 빌드를 써도 결과는 정확함(둘 다 대조검증함).
- `analyze_sim_noopt.py`: no-opt Sim 출력(`<readout>_scint`의 edep 합 + Cherenkov
  실제 photon count)을 읽어서 S ch/C ch 에너지 분포를 그림. `readDRC.cpp`(C++ 레퍼런스)
  로직을 이식.
- `analyze_sim_fastsim.py`: fastSim/fullSim 출력(두 채널이 이미 merge된
  `DRcaloSiPMreadoutSimHit`, `IsCerenkov(cellID)`로만 구분 가능)을 읽어서 동일하게
  S ch/C ch 분포 + waveform/wavelength 정보를 그림. `readDRC_fullOpt.cpp` 로직을 이식.

o1의 4개 콤보(eminus/piplus × noOpt/fastSim, 각 1000 event)에 대해 실행 완료,
`example/analysis/output/*.root`에 결과 저장됨. o3(crystal ECAL 포함) 결과 해석은
아직 미착수(어떻게 읽는지 확립 안 됨, 추후 과제).

---

## 8. Digi 파이프라인 (요약, 상세는 별도 문서)

Digi(재구성) 파이프라인에서 발견/수정한 버그 3건은
[`example/condor/common/DIGI_PIPELINE_NOTES.md`](/fcc/home/sungwon/2026_Oct_KEY4HEP_tutorial/k4geo/example/condor/common/DIGI_PIPELINE_NOTES.md)에
상세히 정리되어 있습니다 (조사 과정, 근본 원인, 패치, 검증 결과 전부 포함). 여기서는
한 줄 요약만:

1. **DCH/GGTF 초기화 크래시** → 우리 로컬 k4geo와 CVMFS stable의 `k4RecTracker`
   버전이 안 맞아서 발생 → `k4RecTracker`/`genfit`을 로컬로 재빌드해서 해결
   (DIGI_PIPELINE_NOTES.md 섹션 1).
2. **fastSim Digi에서 컬렉션 이름 변경이 무시되는 버그** → `k4RecCalorimeter`의
   `SimulateSiPMwithOpticalPhoton`이 DataHandle을 Property의 C++ 생성자 시점 값으로
   바인딩하는 실제 버그 → 로컬 clone+패치로 해결 (섹션 2).
3. **o3(및 o2) Digi가 VTXBdigitizer 크래시로 조용히 빈 파일만 생성** →
   `DDPlanarDigi`가 64비트 cellID로 32비트 surface map을 조회하는 문제 →
   `CellIDBits=32` 추가로 해결, o2로 대조 실증 테스트까지 완료 (섹션 3).
