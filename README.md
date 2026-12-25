# 근육 작용 도감 (Muscle Action Atlas)

사람 몸의 근육이 수축할 때 뼈와 피부가 어느 쪽으로 움직이는지 짧은 GIF로 보여 준다.

- **근육 251개**, 카드 256장, 작용 GIF **382개**
- 붉어지는 것이 수축하는 근육, 푸른 것이 움직이는 뼈, 화살표가 움직이는 방향이다.
- 근육마다 새 이름, 옛 이름, 라틴어 이름, 이는곳, 닿는곳, 신경을 적었다.

| 앞톱니근: 어깨뼈 위쪽돌림 | 중간볼기근: 골반 수평 유지 | 위팔두갈래근: 팔꿉 굽힘 |
|---|---|---|
| ![앞톱니근](gif/serratus-anterior--scap-up.gif) | ![중간볼기근](gif/gluteus-medius--hip-stab.gif) | ![위팔두갈래근](gif/biceps-brachii--elb-flex.gif) |

## 보는 방법

**부위별 문서** (GitHub에서 바로 보기)

| 부위 | 카드 | 작용 |
|---|---|---|
| [머리·목](docs/head-neck.md) | 85 | 102 |
| [팔·어깨](docs/upper-limb.md) | 56 | 99 |
| [몸통](docs/trunk.md) | 63 | 86 |
| [다리](docs/lower-limb.md) | 52 | 95 |

**검색되는 갤러리**: https://muscle-action-atlas.vercel.app/ 근육, 작용, 신경 이름으로 찾고 부위와 관절로 거를 수 있다. 장요근, 햄스트링, 회전근개 같은 묶음 이름과 옛 이름도 된다. 저장소를 내려받아 `index.html`을 열면 인터넷 없이도 볼 수 있다.

같은 동작의 MP4가 `mp4/`에, 첫 화면 그림이 `poster/`에, 모든 근육의 데이터가 `data/muscles.json`에 있다.

## 꼭 알아 둘 점

- **단순화한 교육용 모형이다.** 한 근육이 한 가지 작용을 하는 모습만 따로 보여 준다. 실제 움직임에서는 여러 근육이 함께 일한다.
- **움직인 각도는 정상 관절가동범위가 아니다.** 방향이 잘 보이도록 정한 값이다. 표정근육, 혀, 골반바닥처럼 움직임이 작은 곳은 과장했다.
- 진단이나 치료 판단의 근거로 쓰지 않는다.
- 카드 47장은 근육 전체 또는 일부를 **단순한 도식 모양**으로 그렸다. 원본 3D 모형에 없는 작은 근육들이고, 해당 카드에 표시했다. 귓속뼈와 고막도 도식이다.
- 여성에게만 있는 근육은 **남성 골격 모형 위에 도식으로** 그렸다.
- 오른쪽 근육을 기준으로 보여 준다.

## 근육을 세는 기준

국제 해부학 용어집 Terminologia Anatomica 2판(TA2, 2019)의 근육계통 목록을 기준으로 삼았다.

- 좌우 한 쌍은 하나로 센다.
- 갈비사이근, 벌레근, 뼈사이근처럼 여러 마디에 되풀이되는 근육은 한 묶음으로 센다.
- 위팔두갈래근의 긴갈래·짧은갈래 같은 갈래는 따로 세지 않는다.
- 등세모근(3), 어깨세모근(3), 큰가슴근(2)은 부분마다 작용이 달라 카드를 나눴다. 그래서 근육은 251개, 카드는 256장이다.
- 두덩곧창자근은 TA2 목록에 독립 항목이 없지만 임상에서 따로 다루어 넣었다.

**넣지 않은 것**

- 사람에 따라 있는 변이 근육: 복장근(sternalis), 맨아래목갈비근(scalenus minimus), 목덜미가로근(transversus nuchae), 갑상샘올림근, 반지뿔근(ceratocricoid), 고유날개근(pterygoideus proprius), 귀 끝패임근, 엄지 손바닥쪽뼈사이근, 다섯째발허리뼈벌림근, 발의 새끼맞섬근, 넙다리곧은근 셋째갈래
- 큰 근육에 합쳐 보여 준 것: 작은모음근(큰모음근), 연골혀근·큰뿔혀근(목뿔혀근), 목·허리 돌림근(돌림근), 방패후두덮개근·모뿔후두덮개근(방패모뿔근·빗모뿔근), 뒤목가로돌기사이근의 가쪽·안쪽 부분
- 민무늬근육(혈관, 창자, 방광, 눈 속 근육 등)과 심장근육

사람마다 있기도 하고 없기도 한 긴손바닥근, 장딴지빗근, 셋째종아리근, 작은허리근, 배세모근 등은 TA2 본목록에 있어 넣고 참고로 적었다.

## 무엇을 어떻게 확인했나

1. **관절 방향**: 굽힘, 벌림, 돌림 등 53개 움직임이 해부학 정의와 같은 방향인지 좌표로 검사했다. 모두 통과했다. (`engine/test_directions.py`)
2. **근육 길이**: 작용마다 수축하는 섬유가 실제로 짧아지는지 검사했다. (`engine/check_length.py`) 등·갈비뼈 사이의 짧은 근육은 뼈 부착점 사이 거리로 따로 검사했다. (`engine/check_segments.py`) 피부, 혀, 골반바닥처럼 뼈가 움직이지 않는 근육은 모양 변화만 검사했으므로 힘의 방향을 증명하지는 않는다.
3. **이는곳·닿는곳·신경·작용**: Z-Anatomy에 실린 설명, 위키백과 근육 목록, StatPearls, 텍사스공대·아칸소대 의대 해부학 표와 견주었다. 귓바퀴 근육처럼 표에 없는 근육 15개쯤은 표로 확인하지 못했다. 문장마다 원전 교과서까지 확인한 것은 아니다. 책마다 다른 내용(신경 분절, 약한 보조 작용)이 있다.

틀린 곳을 찾으면 근육 이름과 작용을 적어 이슈로 남긴다.

## 주소로 바로 열기

`#levator-scapulae`는 근육 카드를, `#levator-scapulae--scap-down`은 그 작용까지 연다. 작용을 누르면 주소가 따라 바뀐다. [움직임 연결 도감](https://movement-chain-atlas-x.vercel.app/)은 `#근육id/관절/방향`으로 연결하고, 카드에서 같은 움직임으로 돌아갈 수 있다.

## 데이터 구조

`data/muscles.json`의 근육마다 바뀌지 않는 `id`가 있고, 작용마다 관절(`joint`)과 방향(`direction`)이 따로 들어 있다. 같은 `motion` 값을 가진 작용을 모으면 함께 일하는 근육을 찾을 수 있다.

```json
{"id":"supraspinatus","name_ko":"가시위근","region":"팔·어깨",
 "actions":[{"motion":"sh-abd30","joint":"glenohumeral","direction":"abduction","gif":"gif/supraspinatus--sh-abd30.gif"}]}
```

## 다시 만들기

근육 자료는 `data/m_*.txt`(마지막 칸의 `note=`는 설명, `ref=이름>DOI`는 출처), 검색용 별칭은 `data/aliases.txt`, 관절 동작은 `data/motions.py`, 뼈가 움직이지 않는 동작은 `data/softs.py`에 있다. 고친 뒤 아래 순서로 만든다. 원본 3D 모형 파일은 커서 넣지 않았다.

```bash
pip install numpy scipy pillow bpy        # ffmpeg 도 필요하다
gcc -O3 -march=native -ffast-math -shared -fPIC engine/raster.c -o engine/raster.so -lm
mkdir model
python tools/1_extract_z_anatomy.py <Z-Anatomy Startup.blend> "$PWD/model"
python tools/2_extract_materials.py <Z-Anatomy Startup.blend> "$PWD/model"
python tools/3_extract_bodyparts3d.py <BodyParts3D stl 폴더> "$PWD/model"
python engine/test_directions.py
python engine/check_length.py length.json
python engine/run.py gif      # 뼈가 움직이는 작용
python engine/soft.py gif     # 표정·혀·골반바닥 등
python site/build.py .        # 데이터, 갤러리, 문서
```

작용 이름만 바꿀 때는 3D 모형 없이 `python tools/relabel.py <클립 id>`로 그림 속 글자를 고친다. 일부만 다시 만들 때는 `--only serratus-anterior`처럼 근육 `id`를 준다.

## 출처와 이용 조건

그림, 영상, 데이터, 코드는 [CC BY-SA 4.0](LICENSE)이다. 출처를 밝히고 같은 조건으로 나누면 쓸 수 있다. 3D 모형의 출처와 바꾼 점은 [ATTRIBUTION.md](ATTRIBUTION.md)에 적었다. 퍼뜨릴 때 그 출처도 함께 적어야 한다.
