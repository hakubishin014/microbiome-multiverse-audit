# 先行研究レビュー（2022–2026）：公共 16S マイクロバイオームデータにおけるメタデータ不確実性と解析パイプライン多宇宙（Multiverse）変動

本ドキュメントは、[plan.md](file:///Volumes/My%20Passport/Antigravity/bioinfo/plan.md) に定めた統一リサーチクエスチョン（RQ）および 2 層サンプリング設計（実験②：メタデータ品質監査＋下流影響評価、実験④：解析パイプライン Multiverse 分散分解）の学術的根拠と差別化点を明確化するため、2022–2026 年の査読付き論文および主要プレプリント計 **33 報** を精査・構造化したレビューである。全引用文献の書誌情報・DOI は [references.bib](file:///Volumes/My%20Passport/Antigravity/bioinfo/docs/references.bib) に収録している。

---

## エグゼクティブ・サマリー：3 領域の統合的ギャップ

1. **テーマ 1（メタデータ監査・正規化, 2023–2026）**：SRA/ENA/BioSample を対象とした大規模監査や、LLM・ルールベースによる自動正規化ツール（`BioMetaHarmonizer`、`MetaHarmonizer`、MISHMASH、FAIR Data Station 等）は 2024–2026 年に急速に充実した。しかし既存研究の大半は「欠損率・MIxS 充足率の記述」または「スキーマ／オントロジーマッピング精度（F1・Recall）」の評価に留まり、**未正規化（M0）→ 正規化（M1）→ 交絡調整（M2）というメタデータ処理段階の違いが、同一 16S 実データの PERMANOVA や DAA の有意性・効果量符号をどれだけ反転させるか**を直接実証した研究は極めて乏しい。
2. **テーマ 2（16S リファレンス DB・デノイジング比較, 2023–2026）**：`SILVA 138.2`、`Greengenes2 (2024.09)`、`GTDB r220` の最新体系や、`DADA2` / `Deblur` / `VSEARCH` の比較研究はモックコミュニティ中心で活発に進んでいる。特に 2026 年の *ISME Communications* 論文は「DB × パイプラインの交互作用」を実証した。一方で、**ソフトウェア版（QIIME 2 旧版 vs 最新版）や DB 旧版・最新版の差分を、下流の複数 DAA 手法・メタデータ交絡調整まで一気通貫で接続したヒト臨床コホート評価**は欠けている。
3. **テーマ 3（DAA 解析変動・Multiverse・符号反転, 2022–2026）**：Nearing et al. (2022) や Tierney et al. (2022) を契機に、仕様曲線（Specification Curve）や組成・スケール不確実性伝播（ALDEx2/3 スケールモデル、PARALLAX）へと議論が高度化した。しかし多くのベンチマークは「既にクレンジング済みのカウント表」を前提とし、**上流のメタデータ品質（M0/M1/M2）・QC・デノイジング・DB・ソフトウェア版と、下流の DAA 手法を同一の 270 通り Multiverse 空間で統合し、効果量分散と符号反転（Sign Flip）の最大ボトルネックを分散分解（Variance Partitioning）で定量化する枠組み**は未確立である。

---

## テーマ 1：公共リポジトリ（SRA/ENA/BioSample）の MIxS 準拠率・メタデータ品質監査・自動正規化（2023–2026）

### 動向の整理
* **大規模アーカイブ品質監査の深化**：2026 年の 2 本の大規模監査プレプリントは、公共データベースの現実を鮮明に示した。Mathlouthi et al. [@mathlouthi2026mena] は 24 か国・60,126 ランを対象に MIxS-MIMS プロキシ充足率と地理座標欠損（構造化座標あり 15% 未満）を定量化し、Oderman et al. [@oderman2026sra] は Google BigQuery で NCBI SRA の腸内メタゲノム 200 万超ランを解析し、汎用タグ `"gut metagenome"`（約 57.9 万ラン）のうち宿主を明示的に特定できたのは **13%** に過ぎないこと、またヒト腸内 BioProject の中央値は **73 ラン/プロジェクト**であることを示した（本研究の Tier 2 設計「60–100 サンプル」が実世界の中央値規模と合致する裏付けとなる）。
* **FAIR 評価バッジとメタデータ駆動ワークフロー**：Kim et al. [@kim2025mishmash] は約 3,300 報を監査し、段階的バッジ基準と自動評価ツール `MISHMASH` を提示した。Nijsse et al. [@nijsse2023fair] とその後継である Ke et al. [@ke2026fair]（*Scientific Data*, 2026）は、MIxS/ISA メタデータ自体が解析パラメータと CWL 実行履歴を駆動するエンドツーエンド FAIR 基盤を構築した。
* **ルールベース＋LLM ハイブリッド正規化の台頭**：Higashi et al. [@higashi2024llm]（40 万超ヒト腸内サンプル）、Ikeda et al. [@ikeda2025biosample]（BioSample 4,000 万件規模への LLM 抽出）、Sundaram et al. [@sundaram2026recall]（CEDAR テンプレート＋LLM による検索再現率向上）に続き、2026 年には純粋 LLM のデータ汚染・ハルシネーションを克服するハイブリッド正規化器 `MetaHarmonizer` [@li2026metaharmonizer] と、NCBI BioSample を一括取得・日付/ISO 国コード正規化する `BioMetaHarmonizer` [@heydarov2026biometaharmonizer] が登場した。

### 先行研究比較表（テーマ 1）

| 著者 | 年 | 雑誌 | データ規模 | 検証した軸 | 未解決のギャップ（本研究との差別化点） |
| --- | --- | --- | --- | --- | --- |
| Nijsse et al. [@nijsse2023fair] | 2023 | *GigaScience* | オミクス試験プロジェクト群（UNLOCK 基盤・ENA 登録用 MIxS テンプレート） | MIxS 準拠テンプレート設計・軽量 RDF 検証・登録前バリデーション | 「新規登録時の予防」が主眼であり、既に SRA/ENA に蓄積されたレガシー 16S データの欠損・表記揺れが下流統計へ与える実害は未検証。本研究は既存公共データの監査と下流影響に直結させる。 |
| Higashi et al. [@higashi2024llm] | 2024 | *bioRxiv* | ヒト腸内マイクロバイオーム 400,000 超サンプル・数千報の関連論文 | 意味クラスタリング＋LLM による論文・補足表・公共 DB からのメタデータ自動抽出・統合、手動キュレーション比の回収率（約 50%） | 抽出回収率の評価に留まり、未正規化 vs 自動正規化メタデータで群間差・交絡調整（PERMANOVA / DAA）を再計算した際の結論乖離は未測定。 |
| Kim et al. [@kim2025mishmash] | 2025 | *Nucleic Acids Research* | 公開ヒト腸内論文 2,929 報＋土壌・真菌等の詳細監査 370 報 | FAIR データ・メタデータ共有の段階的バッジ（Bronze–Gold）評価、MISHMASH による自動コンプライアンス予測、MIxS 項目欠損率 | 論文単位のデータ公開度・記述充足度の監査に特化しており、BioSample レベルの表記揺れや擬似欠損（`NA`, `missing` 等）が引き起こすサンプル脱落や統計判定反転までは追跡していない。 |
| Ikeda et al. [@ikeda2025biosample] | 2025 | *GigaScience* | NCBI BioSample 4,000 万超レコード背景、評価セット 600 サンプル（ChIP-seq 300 / ATAC-seq 300） | LLM による自由記述メタデータからの生物学的属性抽出とオントロジー接地精度 | 主対象はエピゲノミクス（細胞株・遺伝子操作）であり、16S マイクロバイオーム特有の MIxS-MIMS 12 必須項目・環境オントロジー・臨床交絡変数（年齢・性別・BMI）の解析影響は対象外。 |
| Mathlouthi et al. [@mathlouthi2026mena] | 2026 | *bioRxiv* | ENA/SRA 60,126 ラン（51,365 BioSamples、2,373 BioProjects、MENA 24 か国） | MIxS-MIMS 準拠プロキシ充足率、GPS 座標と `geo_loc_name` の地理的不整合（座標あり 15% 未満）、提出遅延、重複 BioSample | 大規模品質監査の枠組みを確立したが記述統計に留まる。本研究は同種の 4 軸監査（Tier 1）に加え、監査で検出したメタデータ欠陥を下流の 16S Multiverse 解析（Tier 2）へ直接接続する。 |
| Li et al. [@li2026metaharmonizer] | 2026 | *bioRxiv* | 33,230 語のオントロジー索引、UKBB-EFO（n=888）・Biomappings-EFO（n=795）・CPTAC/GDC 736 項目 | スキーマ・オントロジー多段正規化（`MetaHarmonizer`）、公開ベンチマークにおける LLM 記憶汚染（contamination）の統制 | 臨床・がんオミクスの属性標準化精度と LLM 汚染制御が主題であり、16S マイクロバイオームの群間比較における交絡制御（M0 vs M1 vs M2）への波及効果は評価していない。 |
| Oderman et al. [@oderman2026sra] | 2026 | *bioRxiv* | NCBI SRA 腸内関連 200 万超ラン（ヒト 110 万超、汎用 `"gut metagenome"` 57.9 万、マウス 34 万） | BigQuery による技術メタデータ vs 生物学的文脈（宿主・疾患）充足率、BioProject あたりラン数分布（ヒト中央値 73） | 技術項目の高充足率と生物学的文脈の深刻な欠損（汎用タグの宿主特定率 13%）を明らかにしたが、メタデータ欠損が二次解析の有意性・効果量方向をどれだけ歪めるかは未検証。 |
| Ke et al. [@ke2026fair] | 2026 | *Scientific Data* | モックメタゲノム（BMOCK12 等）を用いたエンドツーエンド実証 | MIxS/ISA メタデータによる解析ワークフロー自動駆動、CWLProv による実行来歴・製品品質グラフ統合 | 理想的な前向き（prospective）FAIR 実行基盤を示す一方、既存の不完全な公共 16S データを再解析する際に「メタデータ整備」と「パイプライン選択」のどちらが結論への寄与が大きいかは比較していない。 |
| Heydarov et al. [@heydarov2026biometaharmonizer] | 2026 | *Informatics* | NCBI BioSample 細菌ゲノム 2 コホート（*Bacillus cereus* 群 17,573 件、*Klebsiella pneumoniae* 217,226 件） | `BioMetaHarmonizer` による BioSample 一括取得、同義語統合、ISO 8601 日付・ISO 3166-1 国コード標準化、One Health 推定 | 細菌分離株ゲノム疫学向けパイプラインであり、ヒト腸内 16S ケース・コントロール研究における表現型ラベル揺れ・擬似欠損・臨床交絡因子の下流統計影響は検証外。 |
| Sundaram et al. [@sundaram2026recall] | 2026 | *GigaScience* | NCBI BioSample / GEO 評価テストセット群 | CEDAR メタデータテンプレート＋知識ベース誘導型 LLM（GPT-4 等）による標準化と検索再現率（Recall）改善 | データ発見性（Findability / Search Recall）の改善を実証したが、発見・取得した後の統計解析（Reusability の最終段階：群間差・効果量符号の安定性）までは踏み込んでいない。 |

---

## テーマ 2：16S rRNA リファレンス DB（SILVA 138.2, Greengenes2 2024.09, GTDB r220）およびデノイジング手法（DADA2, Deblur, VSEARCH）の比較研究（2023–2026）

### 動向の整理
* **リファレンス DB の刷新と併記標準化**：Greengenes2 [@mcdonald2024greengenes2] が GTDB 由来ゲノム系統樹上に 16S 断片を統合したことで、従来の LPSN 準拠系統樹をとる SILVA（最新 138.2）および厳密なゲノム階級正規化を行う GTDB（r220 等）との系統・命名体系の相違が顕在化した。大規模キュレーション DB である `PRIME` [@zhang2026prime]（53,449 サンプル・111 研究）が **SILVA 138.2 と Greengenes2 2024.09 の両方を並列提供**する設計を採用したことは、単一 DB への依存リスクが広く認識された証左である。
* **DB 選択・前処理・パイプライン交互作用の影響**：Baghbanzadeh et al. [@baghbanzadeh2025curating] は 69 モックコミュニティで SILVA・Greengenes2 等の重複・入れ子配列除去が精度と計算効率を改善することを示し、Kang et al. [@kang2025weighted] は SILVA・Greengenes2・GTDB・RDP・RefSeq の 5 DB で生息域重み付け分類器による誤差低減を検証した。さらに Wright et al. [@wright2026dyslexia] はヒト臨床コホートで Greengenes2・SILVA 等の複数 DB 間での検出差を示し、Li et al. [@li2026interactions]（*ISME Communications*, 2026）は 12 モックデータセット（37 シーケンスイベント）において、**DB（SILVA, Greengenes2, RDP）と解析パイプライン（QIIME 2 vs USEARCH/VSEARCH）の間に強い交互作用**があり、単独の最適 DB は存在しないことを実証した。
* **デノイジング（DADA2 / Deblur）vs クラスタリング（VSEARCH / OTU）のトレードオフ**：Liu et al. [@liu2023crc] は大腸がん（CRC）358 検体で OTU クラスタリング・DADA2・Deblur 間で α 多様性や特徴量数は大きく異なる一方、大域的な群間構造や主要疾患マーカーは比較的安定と報告した。対照的に、Nilsen et al. [@nilsen2024swarm]（高多様性海底堆積物 450 抽出物）や Fares et al. [@fares2025struggle]（227–235 株モック群集）は、DADA2 の過剰分割（over-splitting）や Deblur の高保守性・リード脱落、OTU 手法の過剰統合（over-merging）を定量化した。また Singh & Wahengbam [@singh2026dada2] は QIIME 2 上の DADA2 における V4 トリミング長設定だけでリード残存率と多様性忠実度が変動することを示した。

### 先行研究比較表（テーマ 2）

| 著者 | 年 | 雑誌 | データ規模 | 検証した軸 | 未解決のギャップ（本研究との差別化点） |
| --- | --- | --- | --- | --- | --- |
| Hiergeist et al. [@hiergeist2023reliability] | 2023 | *PLOS ONE* | 26 単一菌株（V1–V2・V3–V4 領域、Ion Torrent 配列） | 5 種の主要 16S パイプラインと付属リファレンス DB における種レベル検出の信頼性・誤分類率 | 単一菌株・Ion Torrent 対象であり、最新の SILVA 138.2 / Greengenes2 2024.09 / GTDB r220 や Illumina V4 臨床ケース・コントロールの DAA 結論への波及は未評価。 |
| Liu et al. [@liu2023crc] | 2023 | *Frontiers in Microbiology* | 大腸がん（CRC）臨床便検体 358 サンプル | 97% de novo OTU クラスタリング vs DADA2 vs Deblur による α/β 多様性、疾患バイオマーカー、機械学習診断性能 | リファレンス DB・ソフトウェア版・複数 DAA 手法・メタデータ交絡調整は固定されており、デノイジング由来変動が DB 変更や DAA 選択と比べて相対的にどれだけ大きいかの分散分解がない。 |
| McDonald et al. [@mcdonald2024greengenes2] | 2024 | *Nature Biotechnology* | 数百万 16S 断片・全ゲノム系統樹（GTDB/LTP 統合）、ヒト腸内ペア 16S–ショットガン大規模コホート | Greengenes2 統一系統樹 vs SILVA / 旧 Greengenes の 16S–ショットガン一致度（UniFrac・効果量相関） | 新 DB 提案論文であり、SILVA 旧版・新版（138 vs 138.2）や Greengenes 旧版・新版（13_8 vs 2024.09）と複数デノイザー・複数 DAA 手法の交差による符号反転リスクは網羅していない。 |
| Nilsen et al. [@nilsen2024swarm] | 2024 | *ISME Communications* | 海洋堆積物 30 グラブ × 3 反復 × 5 抽出キット＝450 DNA 抽出物（1,800 配列変異表） | DADA2、Deblur、Swarm、UNOISE の技術的分散と環境多様性再現性 | 高多様性環境サンプルに特化しており、ヒト腸内ケース・コントロール研究での属レベル集計後の DAA 有意性・効果量反転までは追跡していない。 |
| Fares et al. [@fares2025struggle] | 2025 | *Environmental Microbiome* | 227–235 細菌株（197 種）構成の高複雑度モック群集（PRJNA975486）および mockrobiota | DADA2、Deblur、MED、UNOISE3、UPARSE 等のエラー率、過剰分割（over-splitting）、過剰統合（over-merging）、多様性バイアス | モック群集の真値再現性に焦点があり、実臨床データ特有の交絡因子・疎性・メタデータ不確実性と結びついた際の DAA 結論変動は未検証。 |
| Kang et al. [@kang2025weighted] | 2025 | *Scientific Reports* | 反芻動物ルーメンの 16S アンプリコン＋ショットガン対照データ | SILVA、Greengenes2、GTDB、RDP、NCBI RefSeq の 5 DB 比較および手動重み付け分類器（weighted classifier）の種分類誤差率 | 対象がルーメン生態系かつ分類精度（誤差率・完全分類率）の評価が中心で、ヒト腸内 2 群比較における DAA 有意菌属の一致率・符号反転は評価していない。 |
| Baghbanzadeh et al. [@baghbanzadeh2025curating] | 2025 | *bioRxiv* | 69 モックコミュニティ；4 DB（SILVA 45.2 万→29.2 万配列、Greengenes2 33.8 万→27.8 万、MIMt、RefSeq） | DB クリーニング（重複・入れ子配列除去、命名欠損修正）による DADA2 分類精度（Recall/Precision/F1）と計算効率改善 | DB 整備による分類品質と計算負荷の最適化が主題であり、旧版 vs 最新版 DB・異なるデノイザー・下流 DAA 手法との多要因分散比較は行っていない。 |
| Zhang et al. [@zhang2026prime] | 2026 | *Nucleic Acids Research* | 公開 111 研究・53,449 サンプル（93 身体部位、101 表現型カテゴリ） | 表現型メタデータ統合基盤 `PRIME` における SILVA 138.2 と Greengenes2 2024.09 の並列プロファイリング | 両最新 DB の併記を標準化する重要リソースだが、SILVA 138.2 と Greengenes2 2024.09 の選択差が個別研究の DAA 結論や効果量符号をどの頻度で反転させるかの体系的 Multiverse 検証は対象外。 |
| Singh & Wahengbam [@singh2026dada2] | 2026 | *Biology Methods and Protocols* | 公開 16S V4（Illumina MiSeq 2×250bp、PRJNA1143515 等） | QIIME 2 内 DADA2 のトリミング長（170–200bp 等）・マージ条件がリード残存率・ASV 忠実度・多様性に与える影響 | DADA2 内部パラメータ最適化の単軸検証に限定。本研究はトリミング水準（QC_lenient vs QC_strict）を Deblur/VSEARCH・複数 DB・QIIME 2 バージョン差・DAA と直交比較する。 |
| Wright et al. [@wright2026dyslexia] | 2026 | *PLOS ONE* | 家族ベース臨床コホート 28 名（便 19 検体・唾液 29 検体） | QIIME 2 上での 4 DB（Greengenes2、SILVA、GSR-DB、MIMt）比較による臨床群間分類の一貫性 | 小規模探索コホート（便 19 検体）で DB 軸のみ比較。本研究は 60–100 サンプル規模の 2 コホートで DB 軸と QC・デノイザー・ソフトウェア版・メタデータ・DAA を統合評価する。 |
| Li et al. [@li2026interactions] | 2026 | *ISME Communications* | 公開モックコミュニティ 12 データセット（37 シーケンスイベント、V3–V4 および V4 領域） | DB（Greengenes2、SILVA 138.1、RDP19）× パイプライン（QIIME 2 全長/V4 分類器、USEARCH/VSEARCH）の交互作用 | DB とパイプラインの交互作用を実証した最新重要論文だが、モック群集での分類精度評価に留まる。本研究はその交互作用概念をヒト臨床ケース・コントロールの DAA 符号反転・分散分解へ拡張する。 |

---

## テーマ 3：マイクロバイオーム差次解析（DAA）の解析変動（Analytical Variability / Multiverse）および効果量反転（2022–2026）

### 動向の整理
* **DAA 手法間乖離と FDR 制御の危機（2022–2024）**：Nearing et al. [@nearing2022different] が 38 件の 16S データセットと 14 DAA 手法で有意菌集合の極端な不一致を実証し、Yang & Chen [@yang2022evaluation] が 106 件の実データ由来シミュレーションで RNA-seq 系手法（DESeq2 等）の FDR 破綻を体系化した。これに対し、組成バイアス補正を行う `LinDA` [@zhou2022linda] や共変量・反復測定対応の `ANCOM-BC2` [@lin2024ancombc2]、Bioconductor 上の評価枠組み `benchdamic` [@calgaro2023benchdamic]、現実的スパイクイン＋交絡調整を評価した Wirbel et al. [@wirbel2024realistic]（19 手法比較）、およびシーケンス深度不均衡に対するレアファクション再評価 [@schloss2024rarefaction] が続いた。
* **Multiverse / 仕様曲線（Specification Curve）と符号反転（Sign Flip）の可視化**：Tierney et al. [@tierney2022vibration] は「効果の振動（Vibration of Effects）」の枠組みで多数の解析モデルを網羅し、モデル選択・共変量調整だけで微生物―疾患関連の**効果量符号が逆転する（Sign Flip）**現象を定量化した。さらに Zimmerman et al. [@zimmerman2025teddy]（*Nature Communications*, 2025）は TEDDY コホート（783 名）に対し **11,189 通りの解析仕様**を走査する仕様曲線解析を実施し、解析選択が予測性能と結論を大きく左右することを実証した。
* **2025–2026 年の最新動向（臨床再現性・スケール／組成不確実性）**：Nixon et al. [@nixon2025scale]（*Genome Biology*, 2025）は総菌量（スケール）の不可観測性を明示的にモデル化するスケール不確実性理論（ALDEx2/3 拡張）を提示し、Martín de Arribas et al. [@martindearribas2026daa]（*Bioinformatics Advances*, 2026）は臨床 CRC コホートで 6 DAA 手法（ALDEx2, ANCOM-BC, DESeq2, LEfSe, LinDA, ZicoSeq）間の低い一致率と前処理依存性を再確認した。さらに Andrews et al. [@andrews2026parallax]（*bioRxiv*, 2026 年 10 月）は組成・カウントの確率的不確実性を摂動伝播させる `PARALLAX` を提案している。

### 先行研究比較表（テーマ 3）

| 著者 | 年 | 雑誌 | データ規模 | 検証した軸 | 未解決のギャップ（本研究との差別化点） |
| --- | --- | --- | --- | --- | --- |
| Nearing et al. [@nearing2022different] | 2022 | *Nature Communications* | 公開 16S rRNA 38 データセット | 14 種の DAA 手法間の有意特徴量一致率、前処理（prevalence フィルタ等）・サンプル数・深度の影響 | 上流の 1次解析（QC・デノイジング・DB・ソフト版）およびメタデータ品質（未正規化 vs 正規化・交絡調整）は固定されており、DAA 以外の変動源との相対寄与を比較していない。 |
| Tierney et al. [@tierney2022vibration] | 2022 | *PLOS Biology* | 複数ヒト腸内メタゲノム疾患コホート（T1D, T2D 等）に対する大規模モデル探索 | 「効果の振動（Vibration of Effects）」による共変量・モデル仕様の網羅的変化と関連方向の符号反転（Sign Flip） | 既成のショットガン存在量表上の統計モデル・共変量仕様が主軸であり、16S 一次解析パイプライン（QC/Denoising/DB/Version）と生 BioSample メタデータの汚濁を統合した分散分解は未実施。 |
| Yang & Chen [@yang2022evaluation] | 2022 | *Microbiome* | 実データ 106 件に基づく半パラメトリック・シミュレーション | 14 DAA 手法の経験的 FDR 制御、検出力、深度差・組成効果・スパース性への耐性 | シミュレーション上の統計性能比較に特化しており、実際の公共 16S 生配列（FASTQ）＋未整備 BioSample メタデータから出発した際のエンドツーエンド再現性評価ではない。 |
| Zhou et al. [@zhou2022linda] | 2022 | *Genome Biology* | シミュレーション群および複数実マイクロバイオーム臨床データセット | CLR 変換＋バイアス補正線形モデル（`LinDA`）の FDR 制御、検出力、共変量調整、計算速度 | 単一手法の提案・ベンチマークが目的。本研究では `LinDA` を 5 種 DAA の中核手法として組み込み、上流パイプライン・メタデータ条件との交互作用を評価する。 |
| Calgaro et al. [@calgaro2023benchdamic] | 2023 | *Bioinformatics* | HMP2 クローン病データ等の複数実 16S / ショットガン事例 | Bioconductor 評価基盤 `benchdamic` による分布適合度、経験的 FDR、手法間一致度、事前知識整合性の 4 軸評価 | 入力は既に構築済みの特徴量テーブル（count matrix）に限定されており、上流バイオインフォマティクス処理や生メタデータの正規化前後差分を組み込む設計ではない。 |
| Lin & Peddada [@lin2024ancombc2] | 2024 | *Nature Methods* | シミュレーションおよび複数ヒト腸内コホート（多群・反復測定） | `ANCOM-BC2` による組成バイアス補正、構造ゼロ判定、感度スコア、共変量調整・混合効果モデル | 高性能な単一 DAA 枠組みの提案であり、上流 DB（SILVA vs Greengenes2）やデノイジング差異による属レベル集計の揺らぎに対する耐性は他軸と同時比較されていない。 |
| Wirbel et al. [@wirbel2024realistic] | 2024 | *Genome Biology* | ヒト腸内ショットガン・16S 実データ基盤の現実的スパイクイン＋大規模心代謝疾患コホート | 19 DAA 手法の FDR・感度、および薬剤等の交絡因子未調整による偽陽性発生と多変量調整の効果 | 交絡調整の重要性を強く実証したが、交絡変数は「整備済み」を前提としている。本研究は、公共 BioSample に実際に存在する欠損・表記揺れを放置（M0）した場合と正規化・調整（M1/M2）した場合の差分を直接検証する。 |
| Schloss [@schloss2024rarefaction] | 2024 | *mSphere* | 複数実 16S アンプリコン・シミュレーションデータセット | 不均一シーケンス深度に対するレアファクション vs CSS・DESeq2・相対存在量等の正規化比較 | シーケンス深度正規化という単一処理ステップの検証に焦点。本研究は QC・デノイジング・DB・DAA・メタデータを含む多層 Multiverse 内で相対寄与を位置づける。 |
| Zimmerman et al. [@zimmerman2025teddy] | 2025 | *Nature Communications* | TEDDY コホート 783 名（縦断マイクロバイオーム）、11,189 通りの解析仕様 | 仕様曲線解析（Specification Curve）による前処理・特徴量表現・モデル選択が T1D 予測性能（AUC 等）に与える全変動 | 下流の予測モデリング仕様に焦点を当てた大規模 Multiverse 先行事例だが、16S 一次配列処理（QC/Denoising/DB/QIIME 2 版）と公共リポジトリのメタデータ品質欠陥（M0→M2）は検証軸に含まれない。 |
| Nixon et al. [@nixon2025scale] | 2025 | *Genome Biology* | シミュレーションおよび実マイクロバイオーム・遺伝子発現データセット | 総菌量（スケール）仮定の誤りによる偽陽性・符号誤認の理論解析と、スケール不確実性モデル（ALDEx2/3 拡張） | 組成データ解析の理論的・下流統計的ボトルネックを解明したが、一次解析由来の分類バイアス（DB・デノイザー）やメタデータ汚濁とどちらが結論反転への寄与が大きいかは未比較。 |
| Martín de Arribas et al. [@martindearribas2026daa] | 2026 | *Bioinformatics Advances* | 大腸がん化学療法毒性コホート 36 名（低毒性 11 名 vs 重度毒性 25 名） | 6 DAA 手法（ALDEx2, ANCOM-BC, DESeq2, LEfSe, LinDA, ZicoSeq）間の検出菌一致率、順位相関、前処理・多重検定補正の影響 | 小規模・不均衡な単一コホート（n=36）かつ一次解析（ASV/Taxonomy 生成）とメタデータ条件は固定。本研究は 60–100 検体規模の 2 コホートで一次処理＋メタデータ条件まで統合する。 |
| Andrews et al. [@andrews2026parallax] | 2026 | *bioRxiv* | 真値付きシミュレーション＋マウス 2 モデル（湾岸戦争毒性曝露・外傷性脳損傷） | 組成・確率的カウント不確実性の摂動伝播（`PARALLAX`）、スケール摂動グリッド上の事後安定性指標（$P_{\text{post}}$, $R_{\text{scale}}$） | 既存カウント表の下流頑健化に特化し、ヒト臨床 16S 公開データにおけるメタデータ不確実性（M0/M1/M2）や 1 次パイプライン多宇宙（QC/Denoising/DB/Version）との統合分散分解は対象外。 |

---

## 本研究（[plan.md](file:///Volumes/My%20Passport/Antigravity/bioinfo/plan.md)）の学術的ポジショニングと差別化

上記 33 報の精査から、先行研究は下図のように **「メタデータ監査（上流）」「1次配列処理・DB（中流）」「DAA・Multiverse（下流）」の 3 層が分断** されていることが明らかとなった。

| 研究レイヤー | 先行研究の到達点（2022–2026） | 本研究（②＋④統合設計）の独自貢献 |
| --- | --- | --- |
| **上流：メタデータ品質（②）** | 6 万〜200 万ラン規模の欠損監査 [@mathlouthi2026mena; @oderman2026sra]、FAIR 評価 [@kim2025mishmash]、自動正規化 [@heydarov2026biometaharmonizer; @li2026metaharmonizer] は進展したが、下流統計結論の反転実証が欠落。 | Tier 1（5,000–10,000 BioSamples）で MIxS 充足率・語彙エントロピー・地理矛盾を定量化した上で、Tier 2 実データに **M0（Raw）→ M1（Normalized）→ M2（Adjusted）** を直接適用し、PERMANOVA・DAA の結論変化を実測する。 |
| **中流：1次処理・DB・版（④-1次）** | DB×パイプライン交互作用 [@li2026interactions]、SILVA 138.2 / GG2 2024.09 併記 [@zhang2026prime]、DADA2/Deblur/OTU 比較 [@liu2023crc; @fares2025struggle] は進んだが、多くはモック群集か単一軸検証。 | 同一の公開ヒト腸内 16S V4 生 FASTQ から **QC(2) × Denoising(3: DADA2/Deblur/VSEARCH) × DB(最新/旧版) × QIIME 2 版(2026.10 vs 2024.5)** の計 24 テーブルを M4 Mac 14GB RAM 制約下で再現可能に生成する。 |
| **下流：DAA・分散分解（④-2次）** | 仕様曲線 [@zimmerman2025teddy]、符号反転 [@tierney2022vibration]、6–19 DAA 比較 [@wirbel2024realistic; @martindearribas2026daa]、不確実性伝播 [@nixon2025scale; @andrews2026parallax] は整備済みテーブルが前提。 | 上流・中流・下流（5 DAA 手法）を統合した **270 通りの Multiverse 空間**を構築し、**Significance-Flip Rate・Sign-Flip Rate・Variance Partitioning** により「生物学的解釈の前に結論を最も揺らす最大ボトルネック」を初めて単一枠組みで特定する。 |
