# RF-interaction-analyze

## install openchemlib

```bash
git clone https://github.com/Actelion/openchemlib.git
#Build the project
#To build the project with maven run the following from within the project directory:
cd openchemlib 
./mvnw package
#To build the project using the JDK only (Mac, Linux) run this from within the project directory:
./buildOpenChemLib
```

## 编译
```bash
cd /public/gkxiao/software/openchemlib/examples/rf
CP=../../target/openchemlib-2026.11.4-SNAPSHOT.jar
/usr/lib/jvm/java-21-openjdk-amd64/bin/javac -cp "$CP" -d . RFInteractAnalyzer.java

# 如果提示 javac: command not found（虽然理论上应该存在），则直接安装 JDK 头文件包，然后再编译
sudo apt install openjdk-21-jdk-headless
```

## 计算相互作用
```bash
java -cp ".:$CP" RFInteractAnalyzer receptor.pdb ligand.sdf false > rf_result.tsv 2>&1
# 查看结果文件
cat rf_result.tsv
```
## 分析相互作用
```bash
python analyze_rf.py 9zjd_ligand.sdf rf_result.tsv
```
结果如下：
```
配体原子数: 42
元素组成: {'N': 4, 'C': 15, 'F': 5, 'O': 2, 'S': 1, 'H': 15}

======================================================================
每个配体原子的相互作用汇总（按最高 RF 排序）
======================================================================
 LAtom  Elem  #Int    maxRF  maxRawRF  细节(PAtom@dist→RF)
     2     C     1    4.349     4.023  P3294@3.94→4.35
     0     N     3    3.761     5.728  P520@3.21→3.76, P3455@3.38→0.30, P3457@3.40→0.16
    14     C     2    3.696     2.892  P3292@3.99→3.70, P3294@4.01→2.83
     4     C     3    3.158     2.892  P455@3.91→1.31, P720@3.90→1.47, P3295@3.51→3.16
    24     O     1    2.695     2.919  P496@3.48→2.69
    17     F     4    2.458     3.194  P720@3.50→1.05, P723@3.05→2.46, P727@3.34→1.23, P728@3.14→0.43
     7     C     1    2.313     3.945  P3457@3.59→2.31
    15     C     1    2.162     1.629  P3294@3.96→2.16
    10     C     3    1.735     1.629  P455@3.35→0.94, P3293@3.70→1.73, P3295@3.71→1.30
    16     C     2    1.483     2.892  P3455@3.47→1.48, P3457@3.48→0.65
    18     F     2    1.443     1.732  P3543@3.29→1.44, P3544@3.14→0.49
     8     C     6    1.404     2.655  P105@4.02→0.59, P513@3.53→0.70, P514@3.80→1.40, P525@3.68→0.90, P526@3.87→0.12, P551@3.57→0.97
     3     C     2    1.206     1.629  P3294@3.96→1.11, P3295@3.83→1.21
    26     S     2    1.196     1.107  P3485@3.64→0.85, P3522@4.04→1.20
    20     F     2    1.098     1.054  P40@3.58→1.10, P3460@3.58→0.84
     6     C     1    1.006     2.104  P702@3.87→1.01
    19     F     3    0.970     1.622  P3499@3.37→0.97, P3501@3.32→0.53, P3503@3.21→0.68
    25     O     1    0.937     0.737  P75@3.06→0.94
     5     C     1    0.694     0.801  P3446@3.93→0.69
    12     C     2    0.686     1.043  P105@3.67→0.64, P522@4.08→0.69
    22     N     3    0.445     0.611  P702@3.23→0.45, P717@3.71→0.30, P719@3.72→0.32
     1     N     1    0.271     0.416  P3457@3.34→0.27

======================================================================
氟原子 (F) 的 RF > 1 相互作用
======================================================================
✓ 发现 5 条氟原子参与的 RF > 1 相互作用：
  LAtom=17  PAtom=723  dist=3.046  RF=2.4579  (n3sp2 / n1-sp2)
  LAtom=18  PAtom=3543  dist=3.285  RF=1.4428  (n2sp3 / n1-sp2)
  LAtom=17  PAtom=727  dist=3.341  RF=1.2291  (n3sp3 / n1-sp2)
  LAtom=20  PAtom=40  dist=3.576  RF=1.0981  (n2sp3 / n1-sp3n4)
  LAtom=17  PAtom=720  dist=3.496  RF=1.0499  (n2sp3 / n1-sp2)

======================================================================
所有 RF > 1 的相互作用（按 RF 降序）
======================================================================
  LAtom=2( C)  PAtom=3294  dist=3.935  RF=4.3494  P2L=n2sp2      L2P=n3sp2
  LAtom=0( N)  PAtom= 520  dist=3.206  RF=3.7612  P2L=n1-sp2     L2P=n2sp2
  LAtom=14( C)  PAtom=3292  dist=3.994  RF=3.6963  P2L=n2sp2      L2P=n3sp2
  LAtom=4( C)  PAtom=3295  dist=3.514  RF=3.1582  P2L=n2sp2      L2P=n3sp2
  LAtom=14( C)  PAtom=3294  dist=4.011  RF=2.8340  P2L=n2sp2      L2P=n3sp2
  LAtom=24( O)  PAtom= 496  dist=3.485  RF=2.6947  P2L=n1-sp2     L2P=n1-sp2
  LAtom=17( F)  PAtom= 723  dist=3.046  RF=2.4579  P2L=n3sp2      L2P=n1-sp2
  LAtom=7( C)  PAtom=3457  dist=3.588  RF=2.3135  P2L=n2sp2      L2P=n3sp2
  LAtom=15( C)  PAtom=3294  dist=3.964  RF=2.1620  P2L=n2sp2      L2P=n2sp2
  LAtom=10( C)  PAtom=3293  dist=3.700  RF=1.7347  P2L=n2sp2      L2P=n2sp2
  LAtom=16( C)  PAtom=3455  dist=3.470  RF=1.4828  P2L=n2sp2      L2P=n3sp2
  LAtom=4( C)  PAtom= 720  dist=3.902  RF=1.4713  P2L=n2sp3      L2P=n3sp2
  LAtom=18( F)  PAtom=3543  dist=3.285  RF=1.4428  P2L=n2sp3      L2P=n1-sp2
  LAtom=8( C)  PAtom= 514  dist=3.799  RF=1.4042  P2L=n3sp2      L2P=n1-sp3n2
  LAtom=4( C)  PAtom= 455  dist=3.908  RF=1.3077  P2L=n2sp2      L2P=n3sp2
  LAtom=10( C)  PAtom=3295  dist=3.706  RF=1.2999  P2L=n2sp2      L2P=n2sp2
  LAtom=17( F)  PAtom= 727  dist=3.341  RF=1.2291  P2L=n3sp3      L2P=n1-sp2
  LAtom=3( C)  PAtom=3295  dist=3.825  RF=1.2064  P2L=n2sp2      L2P=n2sp2
  LAtom=26( S)  PAtom=3522  dist=4.038  RF=1.1962  P2L=n1-sp3n3   L2P=n2sp2
  LAtom=3( C)  PAtom=3294  dist=3.957  RF=1.1119  P2L=n2sp2      L2P=n2sp2
  LAtom=20( F)  PAtom=  40  dist=3.576  RF=1.0981  P2L=n2sp3      L2P=n1-sp3n4
  LAtom=17( F)  PAtom= 720  dist=3.496  RF=1.0499  P2L=n2sp3      L2P=n1-sp2
  LAtom=6( C)  PAtom= 702  dist=3.871  RF=1.0064  P2L=n1-sp3n3   L2P=n3sp2
```


