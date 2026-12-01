# Graph-coordinate INDEL PASS calls on chr1 by node class and assembly class (distinct calls; no read criterion)

| chr1 node class | HG008T: normal / tumor-only / neither | COLO829T | HCC1395T | all three |
|---|---|---|---|---|
| inserted sequence, >= 20 bp | 5 / 0 / 0 | 6 / 0 / 0 | 4 / 0 / 0 | 15 / 0 / 0 |
| inserted sequence, 3-19 bp | 10 / 2 / 1 | 10 / 0 / 0 | 3 / 0 / 0 | 23 / 2 / 1 |
| inserted sequence, 1-2 bp | 97 / 23 / 3 | 85 / 6 / 4 | 26 / 0 / 0 | 208 / 29 / 7 |
| other alternative sequence | 8 / 0 / 0 | 4 / 0 / 0 | 2 / 0 / 0 | 14 / 0 / 0 |
| 1-bp alternative base | 7 / 0 / 0 | 3 / 0 / 0 | 1 / 0 / 0 | 11 / 0 / 0 |
| on the GRCh38 path | 6 / 0 / 0 | 10 / 0 / 0 | 13 / 1 / 0 | 29 / 1 / 0 |
| total | 133 / 25 / 4 | 118 / 6 / 4 | 49 / 1 / 0 | 300 / 32 / 8 |

## Calls on nodes off the GRCh38 path with tumor-only assembly support (31)

| chr1 tumor | call | event | node class (bp) | platforms | AF | normal ALT / REF (fraction) | tumor ALT / REF (fraction) | homopolymer | GRCh38 locus |
|---|---|---|---|---|---|---|---|---|---|
| HG008T | 11115061:0 | INS 1 bp (T) | inserted sequence, 3-19 bp (11) | Illumina | 0.48 | 3 / 21 (0.12) | 53 / 27 (0.66) | 19 | chr1:18232206-18232516 |
| HG008T | 5209335:0 | INS 1 bp (A) | inserted sequence, 3-19 bp (4) | Illumina | 0.61 | 10 / 45 (0.18) | 22 / 14 (0.61) | 23 | chr1:110304433-110304446 |
| COLO829T | 8891314:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina+Fiber-seq+ONT | 0.89 / 0.76 / 0.43 | 24 / 88 (0.21) | 37 / 20 (0.65) | 10 | chr1:207489567-207490010 |
| COLO829T | 2882998:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (2) | Illumina | 0.86 | 13 / 20 (0.39) | 8 / 9 (0.47) | 17 | chr1:49203086-49203089 |
| COLO829T | 3050427:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.77 | 15 / 23 (0.39) | 5 / 13 (0.28) | 19 | chr1:53473143-53473197 |
| COLO829T | 8553619:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.75 | 18 / 23 (0.44) | 16 / 9 (0.64) | 18 | chr1:199079518-199079549 |
| COLO829T | 4764982:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina | 0.76 | 16 / 16 (0.50) | 8 / 5 (0.62) | 21 | chr1:97557280-97557309 |
| COLO829T | 4597413:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.76 | 33 / 27 (0.55) | 8 / 8 (0.50) | 19 | chr1:92946876-92946952 |
| HG008T | 4046377:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina | 0.90 | 1 / 28 (0.03) | 41 / 11 (0.79) | 15 | chr1:79029173-79029182 |
| HG008T | 6816487:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.11 | 2 / 57 (0.03) | 39 / 48 (0.45) | 14 | chr1:147614780-147615111 |
| HG008T | 9988832:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (2) | Illumina+PacBio HiFi | 0.90 / 0.61 | 3 / 29 (0.09) | 36 / 10 (0.78) | 12 | chr1:231346846-231346951 |
| HG008T | 10323089:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina+PacBio HiFi | 0.89 / 0.77 | 3 / 29 (0.09) | 47 / 11 (0.81) | 11 | chr1:237449739-237449767 |
| HG008T | 4141431:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina | 0.77 | 4 / 35 (0.10) | 28 / 16 (0.64) | 18 | chr1:81118870-81119124 |
| HG008T | 10917243:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.82 | 5 / 36 (0.12) | 70 / 23 (0.75) | 15 | chr1:15398674-15398785 |
| HG008T | 1974997:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina | 0.64 | 7 / 42 (0.14) | 23 / 8 (0.74) | 21 | chr1:27003253-27003328 |
| HG008T | 8179262:0 | DEL 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.36 | 4 / 24 (0.14) | 33 / 1 (0.97) | 12 | chr1:189827582-189827636 |
| HG008T | 8308532:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.93 | 5 / 31 (0.14) | 31 / 6 (0.84) | 12 | chr1:193158424-193158563 |
| HG008T | 2448409:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.74 | 4 / 15 (0.21) | 23 / 23 (0.50) | 22 | chr1:37868232-37868313 |
| HG008T | 7277191:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.46 | 13 / 41 (0.24) | 43 / 42 (0.51) | 22 | chr1:167040386-167040489 |
| HG008T | 19390371:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.32 | 8 / 21 (0.28) | 16 / 29 (0.36) | 20 | chr1:151261891-151261982 |
| HG008T | 2054236:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina | 0.58 | 8 / 16 (0.33) | 29 / 20 (0.59) | 25 | chr1:29177814-29177894 |
| HG008T | 10527860:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.60 | 13 / 26 (0.33) | 49 / 33 (0.60) | 23 | chr1:8306590-8306719 |
| HG008T | 11482063:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina+PacBio HiFi | 0.51 / 0.46 | 28 / 45 (0.38) | 47 / 47 (0.50) | 13 | chr1:243840493-243840715 |
| HG008T | 8707865:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.32 | 17 / 27 (0.39) | 28 / 36 (0.44) | 22 | chr1:202851570-202851597 |
| HG008T | 6963446:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (2) | Illumina+PacBio HiFi | 0.44 / 0.47 | 21 / 32 (0.40) | 55 / 52 (0.51) | 20 | chr1:160466973-160466975 |
| HG008T | 9127577:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina | 0.30 | 23 / 35 (0.40) | 47 / 40 (0.54) | 22 | chr1:213259540-213259735 |
| HG008T | 11483620:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (2) | Illumina | 0.47 | 17 / 25 (0.40) | 34 / 55 (0.38) | 22 | chr1:243880474-243880484 |
| HG008T | 10608454:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (1) | Illumina | 0.66 | 19 / 22 (0.46) | 55 / 21 (0.72) | 17 | chr1:10135643-10135750 |
| HG008T | 10293351:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina | 0.44 | 21 / 23 (0.48) | 51 / 39 (0.57) | 16 | chr1:236774428-236774433 |
| HG008T | 8589038:0 | INS 1 bp (A) | inserted sequence, 1-2 bp (2) | Illumina | 0.41 | 22 / 22 (0.50) | 23 / 31 (0.43) | 23 | chr1:199956784-199956911 |
| HG008T | 11053740:0 | INS 1 bp (T) | inserted sequence, 1-2 bp (1) | Illumina | 0.62 | 12 / 9 (0.57) | 28 / 27 (0.51) | 25 | chr1:16981932-16982065 |
