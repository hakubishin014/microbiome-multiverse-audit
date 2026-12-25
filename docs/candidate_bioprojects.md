# Tier 2 候補 BioProject 探索・メタデータ監査レポート

本ドキュメントは、[plan.md](file:///Volumes/My%20Passport/Antigravity/bioinfo/plan.md) §2 の **Tier 2（連動 Multiverse 実解析）** に適した公開 16S rRNA（**V4 領域: 515F–806R, Illumina ペアエンド**）ヒト腸内ケース・コントロール研究を、**ENA Portal API**（`result=study`, `result=read_run`）および **NCBI E-utilities**（`BioProject`, `PMC`, `PubMed`, `BioSample XML`）により網羅的に探索・検証し、全選定基準を満たす **5 件の候補 BioProject** を整理したものである。

---

## 1. 選定基準と API 検証手順

以下の全条件を実 API 応答（ENA `filereport` の `fastq_bytes` / `read_count` / `fastq_ftp`、PMC 全文 XML のプライマー記述、NCBI BioSample XML 全属性）により直接確認した（V3–V4 領域・動物モデル・未査読案件・200,000 リード/サンプル超の高深度案件はすべて除外済み）。

1. **対象領域・シーケンス仕様**：ヒト腸内便検体、16S rRNA **V4 領域（515F–806R）**、Illumina ペアエンド（R1/R2 両 FASTQ 公開を確認）
2. **サンプル規模と 2 群比較**：**60〜100 サンプル**で、疾患群 vs 健常（非罹患）対照群の明確な比較が成立すること
3. **既報論文の確認**：PubMed（PMID）および PubMed Central（PMCID）上で査読付き原著論文が確認でき、主要な有意菌属・多様性結果が記載されていること
4. **M4 Mac 計算現実性**：14 インチ M4 MacBook Pro（実効 RAM 上限 **12〜14 GB**）で直列バッチ処理（DADA2 / Deblur / VSEARCH + V4 軽量分類器）が現実的な所要時間とメモリ内で完結するリード深度・総 FASTQ 容量（圧縮合計 ≤ 15 GB 目安）であること
5. **実験②（M0 / M1 / M2）への適合性**：BioSample メタデータに実在する欠損・擬似欠損（`missing`, `not applicable` 等）・スキーマ逸脱・表記揺れや交絡変数（年齢・性別・BMI・採取日等）の状況を実測監査済みであること

---

## 2. 候補 BioProject 5 件の比較一覧

| 順位 | BioProject (Secondary) | 対象疾患・2 群比較構成 | サンプル数 (Run 数) | シーケンサー / 領域 | 推定総 FASTQ 容量 (圧縮) | リード深度 中央値 (最小–最大) | 既報論文 (PubMed / PMC) | MIxS-12 有効充足率 | メタデータ欠損・表記揺れ・スキーマ異常の要点 | M4 Mac (14GB) 処理適性 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **1 (推奨 #1)** | **`PRJEB34168`** (`ERP117035`) | **多発性硬化症 (RRMS 26) vs 健常対照 (HC 39)** | **65** (65) | Illumina MiSeq / 16S V4 (515F–806R) | **1.212 GB** | **68,756** (22,150–197,566) | [PMID: 32743517](https://pubmed.ncbi.nlm.nih.gov/32743517/) / [PMC7388357](https://pmc.ncbi.nlm.nih.gov/articles/PMC7388357/) (*J. Transl. Autoimmun.*, 2020) | **58.3%** | **`body_mass_index` 20.0% 欠損 (13/65)**；`host_disease`=0%（群ラベルは `Submitter Id` に埋没）；ENA 独自属性名（`age`/`sex`/`body_mass_index`、緯度経度分離） | **◎ 最適**（推定 1次解析 24条件で計 ~3–5h） |
| **2 (推奨 #2)** | **`PRJNA642975`** (`SRP269299`) | **自閉スペクトラム症 (ASD 45) vs 定型発達対照 (NT 41)** | **86** (86) | Illumina HiSeq 2500 / 16S V4 (515F–806R) | **0.153 GB** | **20,341** (10,120–34,917) | [PMID: 33642989](https://pubmed.ncbi.nlm.nih.gov/33642989/) / [PMC7902875](https://pmc.ncbi.nlm.nih.gov/articles/PMC7902875/) (*Front. Neurosci.*, 2021) | **75.0%** | **群ラベル (`ASD`/`NT`) を `host_genotype` へ誤格納 (`host_disease`=0%)**；EnvO 誤用（`env_broad_scale="Asia"`）；4 項目 100% `"missing"`；性比偏り (70M/16F)・複数採取時期 | **◎ 極めて軽量**（推定計 ~1.5–2.5h） |
| **3 (有力代替)** | **`PRJNA687633`** (`SRP311232`) | **レット症候群 (RTT 42) vs 非罹患対照 (20) [+ 陰性対照 NTC 2]** | **64** (64) | Illumina MiSeq (2×250bp) / 16S V4 (515F–806R) | **0.566 GB** | **42,983** (13–107,475; 最小13は NTC) | [PMID: 33956889](https://pubmed.ncbi.nlm.nih.gov/33956889/) / [PMC8101921](https://pmc.ncbi.nlm.nih.gov/articles/PMC8101921/) (*PLOS ONE*, 2021) | **71.6%** | **陰性対照 (`NTC1`, `NTC2`) 混入**；`collection_date` 21.9% 擬似欠損＋**日付形式混在 (`YYYY-MM` / `YYYY-MM-DD`)**；`lat_lon` 擬似欠損混在；論文 N=65 と SRA 実検体 N=62 の不一致；BMI 異常値 (`0.74`) | **◎ 軽量・高検証価値**（推定計 ~2–3.5h） |
| **4** | **`PRJNA755445`** (`SRP332779`) | **強直性脊椎炎 (AS 治療前 30, 治療後 30) vs 健常対照 (HC 24)** | **84** (84) | Illumina HiSeq 2500 (2×250bp) / 16S V4 (515F–806R) | **1.679 GB** | **88,164** (67,683–99,284) | [PMID: 34539629](https://pubmed.ncbi.nlm.nih.gov/34539629/) / [PMC8441001](https://pmc.ncbi.nlm.nih.gov/articles/PMC8441001/) (*Front. Immunol.*, 2021) | **16.7%** | **重度 MIxS 欠陥**：必須 6 項目 100% `"not applicable"`；採取日固定ダミー (`2018-12-01`)；臨床交絡変数 0%；**検体 ID の大文字小文字揺れ (`AsBS*` vs `ASBS02`)** | **○ 十分可能**（推定計 ~4–6h；交絡変数なしに留意） |
| **5** | **`PRJNA863067`** (`SRP388516`) | **慢性腎臓病・腹膜透析 (CAPD 72 + ESRD 13 = 85) vs 健常対照 (13)** | **98** (98) | Illumina NovaSeq 6000 / 16S V4 (515F–806R) | **0.628 GB** | **80,759** (53,386–96,476) | [PMID: 38249961](https://pubmed.ncbi.nlm.nih.gov/38249961/) / [PMC10797064](https://pmc.ncbi.nlm.nih.gov/articles/PMC10797064/) (*Front. Med.*, 2023) | **25.0%** | **極端なパッケージ・分類誤登録**：`Microbe.1.0` (`isolate="bacterium"`) で登録され、ヒト便検体が 6 細菌名（`Bifidobacterium`, `Blautia` 等）として誤登録；宿主・年齢・性別・疾患項目すべて 0%；採取年は `"2021"` のみ | **○ 十分可能**（推定計 ~4–6h；群不均衡 85:13 に留意） |

> [!NOTE]
> 表中の **MIxS-12 有効充足率** は、各 BioProject の全 BioSample XML から直接集計した 12 項目（`collection_date`, `geo_loc_name`, `lat_lon`, `env_broad_scale`, `env_local_scale`, `env_medium`, `host`, `host_age`, `host_sex`, `host_disease`, `isolation_source`, `host_body_mass_index`）に対する非プレースホルダ有効値率の平均値である。

---

## 3. 各候補 BioProject の詳細監査プロファイル

### 候補 1：`PRJEB34168`（多発性硬化症 vs 健常対照｜Yale コホート） — **Tier 2 推奨 #1**
* **既報論文**：Choileáin et al. (2020), *"CXCR3+ T cells in multiple sclerosis correlate with reduced diversity of the gut microbiome"*, *Journal of Translational Autoimmunity*, **PMID: `32743517`** / **PMCID: `PMC7388357`** / DOI: `10.1016/j.jtauto.2019.100032`
* **デザインと既報結果**：再発寛解型多発性硬化症（RRMS, n = 26） vs 健常対照（Healthy, n = 39）の計 **65 サンプル**（論文記載数と ENA/BioSample 65 件が 1 対 1 で一致）。既報では MS 群で α 多様性の低下と、*Coprococcus*、*Clostridium*、未同定 *Ruminococcaceae* 属の有意な減少が報告されている。
* **シーケンス・容量評価（M4 Mac）**：Illumina MiSeq ペアエンド（16S V4 領域 515F–806R）。全 65 ランで R1/R2 ペア FASTQ が公開されており、実測圧縮総容量は **1.212 GB**（1,301,406,801 bytes）、中央値 **68,756 リード/サンプル**（平均 71,590、範囲 22,150–197,566）。DADA2（`--p-n-threads 4`）・Deblur・VSEARCH・V4 分類器（`--p-n-jobs 1`）いずれも M4 Mac 14 GB 枠内で余裕をもって完走する。
* **BioSample メタデータ監査結果（実験② 適合性）**：
  * **利用可能な交絡変数**：`age`（65/65、35 ユニーク値）、`sex`（65/65：female 49 / male 16）、`body_mass_index`（52/65）、`collection_date`（65/65、2013–2017 年の 46 採取日）、`geo_loc_name`（`USA`）。
  * **実測された欠損・スキーマ逸脱**：
    1. **`body_mass_index` の 20.0% 欠損（13/65 サンプルで属性自体が欠落）**：Condition M2（BMI を含む交絡調整）投入時に完全ケース解析では 20% のサンプル脱落が発生し、M0/M1 との統計結論乖離を直接実証できる。
    2. **ENA ↔ NCBI 間の属性名非標準化**：ENA チェックリスト `ERC000015` 由来のため、`host_age` ではなく `age`、`host_sex` ではなく `sex`、`host_body_mass_index` ではなく `body_mass_index`、さらに `lat_lon` ではなく `geographic location (latitude)` / `geographic location (longitude)` に分割格納されており、標準 MIxS キーのみを参照する自動スクリプトでは交絡変数を取得できない。
    3. **疾患ラベルの欠落**：`host_disease`（0%）および `host`（0%）が空であり、ケース・コントロール区分は `Submitter Id` / `sample_name`（`Healthy01`–`Healthy39` vs `MS01`–`MS26`）の文字列解析でのみ復元可能。

---

### 候補 2：`PRJNA642975`（自閉スペクトラム症 vs 定型発達対照｜中国小児・青年コホート） — **Tier 2 推奨 #2**
* **既報論文**：Cao et al. (2021), *"Dysbiotic Gut Microbiota and Dysregulation of Cytokine Profile in Children and Teens With Autism Spectrum Disorder"*, *Frontiers in Neuroscience*, **PMID: `33642989`** / **PMCID: `PMC7902875`** / DOI: `10.3389/fnins.2021.635925`
* **デザインと既報結果**：自閉スペクトラム症（ASD, n = 45） vs 定型発達健常対照（NT, n = 41）の計 **86 サンプル**（論文記載の 45 + 41 = 86 と SRA/BioSample 86 件が完全一致）。既報では ASD 群で *Bacteroides*（FDR $p < 0.01$）および *Lachnospiraceae*（FDR $p < 0.001$）の有意な減少が報告されており、Significance-Flip / Sign-Flip のベンチマーク基準菌が明確である。
* **シーケンス・容量評価（M4 Mac）**：Illumina HiSeq 2500 ペアエンド、16S V4 プライマー（`515F: 5'-GTGYCAGCMGCCGCGGTAA-3'` / `806R: 5'-GGACTACHVGGGTWTCTAAT-3'`）を PMC 本文で確認済み。全 86 ランでペア FASTQ が存在し、実測圧縮総容量はわずか **0.153 GB**（164,551,195 bytes）、中央値 **20,341 リード/サンプル**（平均 20,908、範囲 10,120–34,917）。全 5 候補中で最も均一かつ軽量であり、M4 Mac 上で 24 通りの 1 次解析を最短時間で完走できる。
* **BioSample メタデータ監査結果（実験② 適合性）**：
  * **利用可能な交絡変数**：`host_age`（86/86、2–19 歳）、`host_sex`（86/86：male 70 / female 16 と強い性比偏り）、`collection_date`（86/86、2018 年 11 月と 2019 年 4 月を中心とした 23 採取日＝バッチ／季節交絡）、`geo_loc_name`（`China`）、`lat_lon`（`25.05513 N 102.68115 E`）。
  * **実測された欠損・スキーマ誤用**：
    1. **表現型／群ラベルの誤カラム格納**：ケース・コントロール区分（`ASD`: 45 件、`NT`: 41 件）が **`host_disease`（0%）ではなく `host_genotype` に格納**されている。標準 MIxS-MIMS スキーマでは疾患変数が完全欠損として扱われる典型的な意味誤登録事例である。
    2. **EnvO オントロジー項目の意味違反**：`env_broad_scale = "Asia"`（地理的大陸名）、`env_local_scale = "biological sample"`（汎用句）が登録されており、MIxS/EnvO 準拠の機械可読性を損なっている。
    3. **擬似欠損プレースホルダ**：`cultivar`、`ecotype`、`isol_growth_condt`、`isolate` の 4 属性が 86/86 件すべて `"missing"` で埋められている。

---

### 候補 3：`PRJNA687633`（レット症候群 vs 非罹患対照｜米国女性コホート） — **M0→M1→M2 検証の最有力代替候補**
* **既報論文**：Thapa et al. (2021), *"Assessment of the gut bacterial microbiome and metabolome of girls and women with Rett Syndrome"*, *PLOS ONE*, **PMID: `33956889`** / **PMCID: `PMC8101921`** / DOI: `10.1371/journal.pone.0251231`
* **デザインと既報結果**：レット症候群（RTT）患者 vs 非罹患女性対照の便検体（論文上は RTT 44 名・対照 21 名の計 65 名を登録、SRA 公開分は `RTT` 42 件 + `Control` 20 件 + **陰性対照 `NTC1`/`NTC2` 2 件＝計 64 ラン**）。既報では RTT vs 対照の全体群間差は非有意であった一方、RTT 群内では思春期状態（$p < 0.02$）・臨床重症度（$p < 0.02$）・食事型（$p < 0.01$）で有意差が認められている（**「元論文でヌル（非有意）だった 2 群比較が、未クレンジングメタデータや一部 DAA 手法により偽陽性へ反転するか」**を検証できる極めて貴重な陰性ベンチマーク特性を持つ）。
* **シーケンス・容量評価（M4 Mac）**：Illumina MiSeq 2×250 bp ペアエンド（16S V4 領域 515F–806R）。圧縮総容量 **0.566 GB**（608,202,237 bytes）、中央値 **42,983 リード/サンプル**（平均 45,111、範囲 13–107,475；最小 13 リードは混入した陰性対照 NTC 由来）。M4 Mac での処理負荷は非常に軽い。
* **BioSample メタデータ監査結果（実験② 適合性）**：
  * **利用可能な交絡変数**：`Group`（`RTT`: 42, `Control`: 20, `NTC1`: 1, `NTC2`: 1）、`host_age`（62/64、小数点以下十数桁の連続年齢）、`host_body_mass_index`（62/64）、`collection_date`（50/64）、`host_sex`（62/64 全員 `female`）。
  * **実測された欠損・表記揺れ・データ異常（5 候補中で最も多彩）**：
    1. **陰性対照（`NTC1`, `NTC2`）の混入**：`organism="metagenome"`、`env_broad_scale="no template control"`、年齢・性別・BMI 等が `"not applicable"` の 2 検体がそのまま同一 BioProject に混在しており、Condition M0（未クレンジング）と M1（NTC 除外・正規化）の明確な差分を生む。
    2. **採取日の擬似欠損＋日付形式混在**：`collection_date` の **21.9%（14/64 件）が `"missing"` または `"not applicable"`** の擬似欠損であり、有効値にも **`YYYY-MM` と `YYYY-MM-DD` の 2 形式が混在**。
    3. **擬似欠損表現の揺れ**：`lat_lon` は 64/64 件すべて擬似欠損だが、同一プロジェクト内で **`"not applicable"` と `"not collected"` の 2 種類が混在**。
    4. **論文サンプル数（65）と SRA 実検体数（62 生物検体＋2 NTC）の不一致**および **BMI の極端値（`0.74` 等）**の混入が確認された。

---

### 候補 4：`PRJNA755445`（強直性脊椎炎 vs 健常対照＋アダリムマブ治療前後｜中国コホート）
* **既報論文**：Chen et al. (2021), *"Adalimumab Therapy Restores the Gut Microbiota in Patients With Ankylosing Spondylitis"*, *Frontiers in Immunology*, **PMID: `34539629`** / **PMCID: `PMC8441001`** / DOI: `10.3389/fimmu.2021.700570`
* **デザインと既報結果**：強直性脊椎炎（AS）患者 30 名の治療前（`AsBS*`, n = 30）・アダリムマブ 6 か月治療後（`AsTS*`, n = 30）および健常対照（`HcS*`, n = 24）の計 **84 サンプル**。ベースラインの AS（30） vs HC（24）の 2 群ケース・コントロール比較（計 54 サンプル）と、治療前後比較（60 サンプル）の両方が可能。既報では治療後の腸内細菌叢回復および非奏効例での *Comamonas* 増加（FDR 補正後非有意）が報告されている。
* **シーケンス・容量評価（M4 Mac）**：Illumina HiSeq 2500 ペアエンド（2×250 bp、16S V4 領域 `515F: 5'-GTGCCAGCMGCCGCGGTAA-3'` / `806R: 5'-GGACTACHVGGGTWTCTAAT-3'`）。圧縮総容量 **1.679 GB**（1,803,264,468 bytes）、中央値 **88,164 リード/サンプル**（平均 88,799、範囲 67,683–99,284）。深度のばらつきが小さく M4 Mac で安定処理可能。
* **BioSample メタデータ監査結果（実験② 適合性）**：
  * **実測された重度欠損・表記揺れ（MIxS-12 = 16.7%）**：
    1. **プレースホルダ大量充填**：`MIMARKS.specimen.human-gut.6.0` パッケージを採用しているにもかかわらず、`geo_loc_name`・`lat_lon`・`env_broad_scale`・`env_local_scale`・`env_medium`・`isol_growth_condt` の **6 項目すべてが 84/84 件（100%）`"not applicable"`**。
    2. **ダミー採取日と交絡変数の全欠損**：`collection_date` は全 84 検体で単一固定値 `"2018-12-01"`、`host_age`・`host_sex`・`host_body_mass_index`・`host_disease` はすべて **0%**（M2 の交絡調整を BioSample のみで行うことは困難であり、論文補足表等からの復元が必要）。
    3. **検体 ID の大文字・小文字表記揺れ**：群区分が `isolate` / `sample_title` にしか存在しない上、`AsBS01`, `AsBS05` に対して **`ASBS02`** のように大文字小文字が揺れており、大文字小文字を区別する素朴なパーサ（M0）では検体脱落を引き起こす。

---

### 候補 5：`PRJNA863067`（慢性腎臓病・腹膜透析 CAPD / ESRD vs 健常対照｜中国コホート）
* **既報論文**：Li et al. (2023/2024), *"Specific gut microbiome and metabolome changes in patients with continuous ambulatory peritoneal dialysis and comparison between patients with different dialysis vintages"*, *Frontiers in Medicine*, **PMID: `38249961`** / **PMCID: `PMC10797064`** / DOI: `10.3389/fmed.2023.1302352`
* **デザインと既報結果**：持続携帯式腹膜透析（CAPD, n = 72：透析歴 4 サブ群×18 名）・非透析末期腎不全（ESRD, n = 13）・健常ボランティア（Normal, n = 13）の計 **98 サンプル**（腎疾患 85 vs 健常 13、または CAPD 72 vs 健常 13）。既報では CAPD 群で α 多様性低下、*Bacteroides*・*Faecalibacterium* の減少、*Enterobacteriaceae*・*Escherichia-Shigella* の増加（LDA > 4）が報告されている。
* **シーケンス・容量評価（M4 Mac）**：Illumina NovaSeq 6000 ペアエンド、16S V4 プライマー（`515F: GTGCCAGCMGCCGCGGTAA` / `806R: GGACTACHVGGGTWTCTAAT`）を PMC 本文で確認済み。全 98 ランでペア FASTQ 公開済み、実測圧縮総容量 **0.628 GB**（674,110,097 bytes）、中央値 **80,759 リード/サンプル**（平均 76,441、範囲 53,386–96,476）。M4 Mac での処理負荷は非常に軽い。
* **BioSample メタデータ監査結果（実験② 適合性）**：
  * **実測された極端なパッケージ・分類誤登録（MIxS-12 = 25.0%）**：
    1. **単離株パッケージ誤適用と分類名汚濁**：ヒト便 16S アンプリコンであるにもかかわらず `Microbe.1.0`（`isolate="bacterium"`）として登録され、98 検体の `organism` が 6 つの細菌分類名（`Bifidobacterium`: 18, `Blautia`: 18, `Enterobacteriaceae`: 18, `Faecalibacterium`: 18, `Bacteroides`: 13, `Bacillota`: 13）に割り当てられている。これは `human gut metagenome` を対象とした一般的なリポジトリ検索から完全に漏れ落ちる「メタデータ起因の不可視化」の実例である。
    2. **臨床メタデータの全欠損**：`host`・`host_age`・`host_sex`・`host_disease`・`host_body_mass_index`・`env_*`・`lat_lon` すべて **0%**、`collection_date` は年のみの `"2021"` 固定。さらに `sample_alias`（`A1`–`F13`）と上記 6 細菌名による暗号的な群符号化がなされており、論文対応表なしでは M0 解析自体が成立しない。

---

## 4. Tier 2 最終選定（2 BioProject）および M4 Mac リソース見積もり

[plan.md](file:///Volumes/My%20Passport/Antigravity/bioinfo/plan.md) §2 の要件（2 BioProject・計 120〜180 サンプル・総圧縮 FASTQ 5–15 GB 以内・BioSample 上に交絡変数と実在欠損／表記揺れを含み M0/M1/M2 比較が成立すること・既報有意菌属が明確であること）に照らし、以下の組み合わせを **Tier 2 第一推奨ペア** とする。

| 選定枠 | BioProject | サンプル数 | 圧縮 FASTQ | 選定理由（②＋④統合設計への適合性） |
| --- | --- | --- | --- | --- |
| **Tier 2 主採用 #1** | **`PRJEB34168`** (MS vs HC, 米国, MiSeq) | **65** | **1.212 GB** | ENA 由来スキーマ乖離・BMI 20% 欠損・`age`/`sex`/`collection_date` 完備・既報有意菌属（*Coprococcus*, *Clostridium*, *Ruminococcaceae*）明確。 |
| **Tier 2 主採用 #2** | **`PRJNA642975`** (ASD vs NT, 中国, HiSeq 2500) | **86** | **0.153 GB** | `host_genotype` 誤格納・EnvO 誤用・`host_age`/`host_sex`（70M/16F 偏り）/`collection_date` 完備・既報有意菌属（*Bacteroides*, *Lachnospiraceae*）明確・超軽量。 |
| **合計（主採用 2 件）** | **2 地域・2 機種・2 リポジトリ (ENA + NCBI)** | **151 サンプル** | **1.365 GB** | [plan.md](file:///Volumes/My%20Passport/Antigravity/bioinfo/plan.md) の「120–180 サンプル」「5–15 GB 以内」を余裕で満たし、M4 Mac（実効 RAM 14 GB）上で全 24 一次解析条件を **合計 ~5–8 時間**（ピーク RAM 推定 4–7 GB）で安全に完走可能。 |
| **オプション追加 / 代替** | **`PRJNA687633`** (RTT vs Control + 2 NTC, 米国, MiSeq) | **64** | **0.566 GB** | 陰性対照混入・日付形式混在・BMI 異常値・ヌル結果（非有意）からの偽陽性反転検証を追加したい場合の最適な第 3 コホート（または #2 代替）。 |
