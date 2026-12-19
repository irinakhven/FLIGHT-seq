# Novel splice chains in the all19 atlas

QC'd atlas cells: 51,923; replicate libraries: 18 (early 3 need 2, intermediate 11 need 8, adult 4 need 3).

## Chain classes (UMIs in QC cells)

| chain_class   |   chains |   expressed |             umis |   umi_share |
|:--------------|---------:|------------:|-----------------:|------------:|
| fc_FSM        |      890 |         890 | 741759           |      0.0023 |
| fc_ISM        |    11614 |       11614 |      1.14499e+07 |      0.0349 |
| fc_NIC        |    11790 |       11790 |      7.53288e+06 |      0.0229 |
| fc_NNC        |    12680 |       12680 |      3.68892e+06 |      0.0112 |
| fc_fusion     |     5323 |        5323 |      1.89859e+06 |      0.0058 |
| fc_other      |     5277 |        5277 | 882229           |      0.0027 |
| gencode       |   222192 |      215889 |      4.09131e+07 |      0.1245 |
| shared        |    61405 |       61389 |      2.61408e+08 |      0.7957 |

## Novel chains (NIC/NNC, flightcollapse-only chain units)

- expressed in QC cells: 24,470; with >= 20 UMIs: 23,258
- confidence (>= 20 UMIs): {'high': 19036, 'medium': 3768, 'low': 454}
- stage pattern (>= 20 UMIs): {'all_stages': 10905, 'not_reproducible': 6074, 'multi_stage': 2488, 'one_stage:early': 1966, 'one_stage:adult': 1449, 'stage_enriched:early': 139, 'stage_enriched:adult': 106, 'one_stage:intermediate': 61, 'stage_restricted:early': 45, 'stage_restricted:adult': 21, 'stage_enriched:intermediate': 4}
- cell-type specific: 309; stage shift within a cell type: 203

### By event (vs the closest annotated chain)

                                         chains       umis  high  repro_all  celltype  stage_shift
event                                                                                             
alternative first exon (known junction)    2897  2199867.0  2710       1731        59           43
novel first exon / TSS                     4618  1540480.0  3210       1542       111           71
alternative last exon (known junction)     2019  1172248.0  1894       1071        18           14
known exon in a new context                 703   811650.0   629        442        19            6
novel last exon                            2575   802842.0  1862        992        15           15
known 3' site in a new context             1059   750299.0  1005        671        14           11
known skipping in a new context            1307   702595.0  1222        816        21            7
novel exon skipping                        1444   597468.0  1211        742         2            5
known 5' site in a new context              978   585250.0   927        641         7            3
novel 3' splice site                       1156   559971.0   946        530        10            6
novel 5' splice site                       1091   416690.0   855        506         9           11
no annotated reference                     1607   341403.0  1066        269         4            5
novel cassette exon                         689   236058.0   513        345         7            2
new combination of known junctions          334   176823.0   320        212         3            0
complex, novel junction                     311   134248.0   244        141         3            1
cassette exon with new boundaries           224    91288.0   179        135         6            3
intron retention                            246    87165.0   243        119         1            0

### High confidence and reproducible in >= 2 stages: 11,916 chains in 5,651 genes

- **alternative first exon (known junction)**: GNB1 (246,796; 90%), HNRNPH3 (25,670; 29%), PRKCSH (24,798; 41%), PRCD (19,947; 45%), DAPK3 (18,105; 86%), ADD1 (16,817; 21%), PLD3 (14,899; 13%), SEPTIN2 (13,379; 12%), HNRNPC (12,201; 5%), SLC38A5 (12,097; 25%), ADD1 (12,048; 15%), GNB1 (11,527; 4%)
- **alternative last exon (known junction)**: GPM6B (46,912; 14%), GPM6B (38,390; 11%), RBMX (23,733; 17%), RBMX (21,092; 15%), MAP3K13 (20,922; 44%), HP1BP3 (20,152; 38%), CNGB1 (19,729; 19%), APOO (17,722; 36%), SDCCAG8 (16,043; 64%), MSI2 (14,766; 23%), HNRNPA2B1 (13,483; 4%), DUSP12 (10,153; 42%)
- **cassette exon with new boundaries**: NIPAL3 (5,283; 41%), TSPAN6 (3,730; 5%), SLC40A1 (2,775; 8%), AMPH (2,095; 13%), DNAJB6 (2,002; 2%), ASIC4 (1,928; 7%), ITPA (1,897; 11%), ASIC4 (1,591; 6%), PITPNM1 (1,409; 7%), PPP3CC (1,390; 14%), PRPF38B (1,224; 5%), PSMC6 (1,211; 2%)
- **complex, novel junction**: WSB1 (7,068; 6%), RAX2 (5,410; 4%), PDE6G (4,637; 1%), PAXX (3,134; 10%), SEPTIN4 (2,632; 1%), TRIM9 (2,231; 12%), PTP4A3 (2,125; 2%), RO60 (1,944; 3%), COASY (1,770; 9%), CARD19 (1,468; 10%), ACYP2 (1,287; 4%), PDLIM5 (1,283; 6%)
- **intron retention**: IMPDH1 (6,310; 7%), ARR3 (4,690; 1%), SEPTIN4 (4,325; 2%), RBM17 (2,790; 7%), SURF2 (2,055; 13%), PDLIM7 (2,010; 6%), VPS28 (1,984; 3%), MATCAP1 (1,963; 14%), SNAP23 (1,702; 17%), VPS28 (1,570; 3%), HDAC1 (1,376; 4%), MRI1 (1,292; 28%)
- **known 3' site in a new context**: HNRNPK (62,357; 21%), HNRNPR (46,336; 44%), SAG (31,874; 20%), SNX2 (18,376; 39%), GNB3 (13,814; 2%), GNAT1 (12,925; 4%), GNAT1 (11,443; 4%), TMEM63B (7,274; 60%), DENND10 (6,917; 40%), MAP2 (5,875; 12%), EMC9 (5,645; 20%), ARFGAP1 (5,396; 38%)
- **known 5' site in a new context**: SEPTIN4 (54,523; 28%), ARR3 (15,625; 5%), TSPAN6 (10,071; 13%), EIF3K (8,620; 10%), ILVBL (6,303; 22%), TAFA4 (5,730; 10%), CCNL2 (5,558; 19%), SLC38A3 (5,497; 12%), CIB1 (4,783; 17%), NELFCD (4,149; 10%), PDE6B (4,128; 13%), BAG6 (3,999; 8%)
- **known exon in a new context**: PSAP (293,995; 81%), IMPDH1 (53,612; 60%), ATP1B2 (26,469; 25%), CADM1 (22,916; 10%), ATP1B2 (17,919; 17%), GUK1 (10,389; 3%), RUFY3 (9,804; 24%), CADM1 (9,587; 4%), PACSIN2 (8,414; 48%), MTFR1 (8,402; 37%), MAP2 (6,664; 14%), MAP2 (5,999; 13%)
- **known skipping in a new context**: CADM1 (16,665; 7%), HNRNPM (13,963; 15%), YBX1 (11,470; 3%), SPOP (8,745; 17%), HNRNPM (8,393; 9%), TXNL4A (6,835; 11%), ANO2 (6,381; 41%), CA14 (6,361; 29%), STMN4 (6,123; 11%), SLC22A17 (5,752; 8%), PLPP1 (5,188; 36%), DGUOK (5,062; 9%)
- **new combination of known junctions**: PMEL (9,327; 9%), PRMT1 (5,811; 3%), RNF167 (4,734; 10%), HNRNPH3 (4,422; 5%), SRSF5 (4,136; 2%), CNOT2 (4,013; 12%), PPIE (3,816; 16%), SGIP1 (3,282; 17%), ARPC2 (2,554; 2%), ARL16 (2,543; 8%), PTP4A3 (2,310; 2%), SGIP1 (2,249; 12%)
- **no annotated reference**: novelGene:chr22:22401993-22408696- (34,605; 63%), novelGene:chr10:2603279-2611192- (10,449; 94%), novelGene:chr22:22401993-22408696- (9,326; 17%), TAL2 (7,728; 77%), novelGene:chr22:22401993-22408696- (5,738; 10%), NCOR1 (5,557; 11%), ENSG00000231747 (5,168; 66%), novelGene:chr7:69285425-69349351+ (3,703; 41%), novelGene:chr6:79815863-79840100+ (3,520; 90%), novelGene:chr9:7786103-7794798- (3,316; 96%), RNU6-1129P (3,269; 63%), novelGene:chr5:91402204-91603644- (3,155; 62%)
- **novel 3' splice site**: STX3 (87,071; 85%), TULP1 (37,273; 18%), TLN1 (11,094; 55%), GNB3 (10,461; 2%), TMEM244 (7,870; 45%), VSX2 (7,711; 27%), DIRAS2 (7,064; 20%), SEPTIN7 (6,547; 5%), GNAT1 (6,451; 2%), TULP1 (5,514; 3%), DGUOK (5,165; 9%), NDUFA8 (4,201; 6%)
- **novel 5' splice site**: ANAPC16 (13,609; 18%), C7orf50 (11,667; 20%), BRK1 (9,691; 10%), TAFA4 (7,867; 14%), GADD45G (7,736; 6%), C19orf81 (6,887; 71%), TULP1 (5,052; 2%), ARL3 (3,812; 4%), ZNF32 (3,774; 14%), EWSR1 (3,712; 3%), TRAK1 (3,438; 10%), ENSG00000285876 (3,424; 97%)
- **novel cassette exon**: H2AC6 (6,850; 22%), RBX1 (6,389; 8%), ZNF385B (4,295; 43%), INTS13 (3,584; 28%), UQCC2 (3,329; 4%), KIFAP3 (2,971; 7%), TMEM123 (2,671; 7%), SLC40A1 (2,574; 7%), FARSB (2,499; 9%), RBP3 (2,422; 3%), IGBP1 (2,046; 4%), TIMM17A (1,927; 4%)
- **novel exon skipping**: novelGene:chr3:64453530-64462966- (25,690; 85%), ZNF326 (13,324; 23%), RS1 (13,071; 4%), ARR3 (11,942; 4%), SCG3 (8,900; 9%), TULP1 (8,290; 4%), TDRD7 (7,255; 26%), OPN1SW (5,451; 19%), NAA38 (5,171; 11%), ENSG00000280071 (5,089; 16%), SAMD7 (4,336; 8%), MRPS18B (4,065; 10%)
- **novel first exon / TSS**: CADPS (22,077; 80%), UNC119 (21,850; 3%), DCAF1 (15,608; 74%), KLF16 (15,424; 85%), ZNF429 (13,229; 62%), UNC119 (10,789; 1%), NSMCE2 (10,724; 51%), MRPL18 (8,952; 20%), STK24 (8,821; 66%), CD47 (7,970; 24%), ENSG00000256783 (7,681; 69%), WDR1 (7,345; 15%)
- **novel last exon**: VAX2 (21,038; 47%), PRCD (10,968; 25%), RP1 (10,158; 11%), ELOF1 (8,093; 25%), RPL37 (6,880; 6%), CDC42SE2 (5,996; 66%), PRCD (5,197; 12%), STX3 (4,143; 4%), INVS (4,072; 68%), VHL (3,940; 23%), PDE6G (3,660; 1%), SLC1A7 (2,851; 5%)

## Novel-dominant genes (tier A/B in >= 2/3 of a stage's libraries)

- w20-21: 321 genes: novelGene:chr3:164954072-165007174+, novelGene:chr20:60692364-60705126+, ANO2, PTPRM, CARMIL1, CNNM4, TTC32, TAL2, ZNF181, novelGene:chr10:2603279-2611192-, PLD4, ENSG00000256783, KIAA1614, PLCH2, TMEM63B, LRRFIP1, MARCHF1, HSD17B14, TMEM244, KLF16, UBXN11, RNU6-1129P, SAMSN1, novelGene:chr11:90636139-90644494-, novelGene:chr17:80417458-80427897-, KLHDC10, MYL5, INVS, ZNF446, ARHGEF7, IQSEC1, ENSG00000231747, novelGene:chr16:84240109-84295493+, novelGene:chr4:25405788-25535382-, MCF2L2, CDC42SE2, ARVCF, PDC-AS1, ENSG00000259017, ANO7
- w26-32: 210 genes: PSAP, GNB1, STX3, IMPDH1, novelGene:chr22:22401993-22408696-, PRCD, SLC38A5, novelGene:chr3:64453530-64462966-, CADPS, SDCCAG8, UBAP2L, PLEKHA1, KIFC3, ZNF429, DAPK3, NSMCE2, UBXN11, KLF16, TMEM244, HSD17B14, MARCHF1, LRRFIP1, TMEM63B, PLCH2, KIAA1614, ENSG00000256783, PLD4, novelGene:chr10:2603279-2611192-, ZNF181, TAL2, TTC32, CNNM4, ARVCF, CDC42SE2, MCF2L2, novelGene:chr4:25405788-25535382-, novelGene:chr16:84240109-84295493+, ENSG00000231747, IQSEC1, ARHGEF7
- w38: 342 genes: STK39, PSAP, GNB1, STX3, IMPDH1, novelGene:chr22:22401993-22408696-, CAMK1D, CTNNA2, NR6A1, MTHFD1L, PTPRM, ENSG00000231747, novelGene:chr16:84240109-84295493+, novelGene:chr4:25405788-25535382-, MCF2L2, CDC42SE2, ARVCF, CNNM4, TTC32, TAL2, ZNF181, novelGene:chr10:2603279-2611192-, PLD4, ENSG00000256783, KIAA1614, PLCH2, TMEM63B, ZNF273, RANBP9, novelGene:chr6:79815863-79840100+, ENSG00000287069, CCDC172, RALYL, RNU6-1129P, SAMSN1, novelGene:chr11:90636139-90644494-, novelGene:chr17:80417458-80427897-, KLHDC10, MYL5, INVS

## Cell-type-specific novel chains (top by |dPSI|)

- Amacrine_cells: GNB1 (-0.55, alternative first exon (known junction)), SEMA6A (+0.50, known skipping in a new context), ABLIM1 (+0.46, alternative first exon (known junction)), IMPDH1 (-0.44, known exon in a new context), SGIP1 (+0.44, known skipping in a new context), SYNE2 (+0.36, novel first exon / TSS), MARCHF1 (+0.33, known skipping in a new context), CNOT10 (+0.33, novel first exon / TSS), RGS3 (+0.30, novel first exon / TSS), MSI2 (+0.30, alternative first exon (known junction))
- Bipolar_cells: KCNMA1 (+0.56, novel last exon), ARVCF (+0.54, alternative first exon (known junction)), SLC38A10 (+0.54, known 3' site in a new context), KIAA1328 (+0.48, novel 5' splice site), TBC1D1 (-0.48, alternative first exon (known junction)), RABL3 (-0.48, alternative first exon (known junction)), CALCOCO2 (+0.43, known exon in a new context), SRRM3 (+0.43, novel last exon), ZNF536 (+0.42, novel 5' splice site), SRRM3 (-0.42, novel last exon)
- Cone_photoreceptors: HEYL (-0.72, novel first exon / TSS), AKAP3 (+0.66, novel first exon / TSS), DNAJC1 (+0.60, novel first exon / TSS), XPO4 (+0.51, novel first exon / TSS), IFT140 (+0.47, novel cassette exon), CSPG5 (+0.46, novel first exon / TSS), TMEM184B (+0.45, known 3' site in a new context), EDIL3 (+0.44, novel first exon / TSS), ARMH3 (+0.44, novel first exon / TSS), INTS13 (+0.44, novel cassette exon)
- Cycling_cells: ASPM (-0.51, novel first exon / TSS), FBXL5 (+0.50, novel 3' splice site), TTK (-0.34, novel first exon / TSS), KIFC1 (-0.22, novel first exon / TSS), MKI67 (-0.21, alternative first exon (known junction))
- Glia: EMC2 (+0.32, novel first exon / TSS)
- Horizontal_cells: PRKACB (-0.28, novel first exon / TSS)
- Muller_glia: INVS (-0.58, novel last exon), PACSIN2 (-0.54, known exon in a new context), TLN1 (-0.52, novel 3' splice site), ABLIM3 (+0.51, known skipping in a new context), SNX2 (-0.50, known 3' site in a new context), SLC37A4 (-0.48, known 5' site in a new context), NOX4 (-0.47, novel first exon / TSS), XRCC4 (-0.46, novel first exon / TSS), NSMCE2 (-0.44, novel first exon / TSS), DCAF1 (-0.43, novel first exon / TSS)
- Precursors: DIAPH2 (+0.34, novel cassette exon), COL9A2 (+0.34, alternative first exon (known junction)), PANK3 (+0.29, novel 3' splice site), MANEA-DT (+0.27, novel first exon / TSS), RAMP1 (+0.25, novel first exon / TSS), BMPR1B (+0.24, novel first exon / TSS), DIAPH2 (-0.24, novel cassette exon), CYFIP1 (+0.21, alternative first exon (known junction))
- Progenitors: MAP2 (+0.26, known 3' site in a new context)
- RPE_cells: GAP43 (+0.90, novel first exon / TSS), STK24 (+0.85, novel first exon / TSS), STK24 (-0.79, novel first exon / TSS), LIPE (+0.76, alternative first exon (known junction)), ULK4 (+0.70, novel first exon / TSS), PSAP (-0.65, known exon in a new context), STX3 (-0.61, novel 3' splice site), LRRFIP1 (+0.56, alternative last exon (known junction)), LIPE (-0.55, alternative first exon (known junction)), KAT7 (+0.52, alternative first exon (known junction))
- Rod_photoreceptors: RFTN1 (+0.70, novel first exon / TSS), ABLIM3 (+0.48, alternative first exon (known junction)), MAN2A2 (+0.46, known exon in a new context), SLC1A4 (-0.45, alternative first exon (known junction)), AJUBA (+0.43, alternative first exon (known junction)), NEBL (+0.42, novel first exon / TSS), DPY19L1 (+0.40, novel first exon / TSS), SNAP23 (+0.37, intron retention), VAV2 (+0.36, known skipping in a new context), NCOR2 (+0.36, novel first exon / TSS)

## Stage shifts within a cell type (top)

- COTL1: +0.60 in adult vs early (Cone_photoreceptors; novel first exon / TSS)
- CAB39: +0.50 in adult vs intermediate (Rod_photoreceptors; novel first exon / TSS)
- EXOC6: +0.50 in adult vs early (Precursors; novel first exon / TSS)
- SLC1A4: +0.49 in early vs intermediate (Precursors; alternative first exon (known junction))
- RMND5A: +0.47 in early vs intermediate (Precursors; novel first exon / TSS)
- novelGene:chr8:37790313-37798726-: +0.45 in intermediate vs adult (Muller_glia; novel 3' splice site)
- NSMCE2: +0.45 in early vs adult (Cone_photoreceptors; novel first exon / TSS)
- novelGene:chr18:59271843-59346099+: +0.44 in adult vs intermediate (Precursors; novel 5' splice site)
- DNAJC1: +0.43 in adult vs intermediate (Rod_photoreceptors; novel first exon / TSS)
- PALLD: +0.42 in adult vs intermediate (Rod_photoreceptors; alternative first exon (known junction))
- SRRM3: +0.42 in adult vs early (Muller_glia; novel last exon)
- ANO2: +0.41 in early vs adult (Cone_photoreceptors; known skipping in a new context)
- SHROOM2: +0.40 in intermediate vs adult (Rod_photoreceptors; novel first exon / TSS)
- CAPNS1: +0.40 in adult vs early (Cone_photoreceptors; alternative first exon (known junction))
- PNRC1: +0.39 in adult vs early (Cone_photoreceptors; novel first exon / TSS)
- SRRM3: +0.39 in early vs adult (Muller_glia; novel last exon)
- ARFGAP1: +0.38 in early vs adult (Bipolar_cells; known 3' site in a new context)
- PTPRA: +0.38 in adult vs intermediate (Cone_photoreceptors; novel first exon / TSS)
- OAF: +0.38 in early vs intermediate (Precursors; novel first exon / TSS)
- TRIOBP: +0.37 in adult vs intermediate (RPE_cells; alternative first exon (known junction))
- MSRA: +0.36 in adult vs intermediate (Cone_photoreceptors; novel 5' splice site)
- ULK4: +0.36 in adult vs early (Muller_glia; novel first exon / TSS)
- STOX1: +0.36 in adult vs intermediate (Muller_glia; novel first exon / TSS)
- RCC1L: +0.36 in adult vs intermediate (Rod_photoreceptors; novel first exon / TSS)
- DDX10: +0.36 in intermediate vs early (Cone_photoreceptors; novel first exon / TSS)
- CABIN1: +0.35 in adult vs early (Muller_glia; alternative first exon (known junction))
- MANEA-DT: +0.34 in intermediate vs early (Precursors; novel first exon / TSS)
- CD47: +0.34 in adult vs early (Cone_photoreceptors; novel first exon / TSS)
- MEGF9: +0.33 in adult vs intermediate (Rod_photoreceptors; novel first exon / TSS)
- LEMD1: +0.33 in intermediate vs early (Muller_glia; alternative first exon (known junction))
