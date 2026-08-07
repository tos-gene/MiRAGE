# GitHub公開判断ガイド

このフォルダは、MiRAGEのGitHub公開候補だけを元の作業フォルダから分離したステージング用コピーです。第三者データ、実験FASTQ、解析DB、利用者の入力・解析結果は収録していません。

## 先に決めること

1. **公開方針**: プロトタイプであることは、安定マッチング手法を先に公開してよい法的根拠にはなりません。特許出願の可能性が少しでもある場合は、GitHub公開より先に、発明者・権利帰属・共同研究契約・職務発明規程を所属機関の知財担当と確認します。公開後の新規性喪失例外は国ごとに異なるため、最初から当てにしません。
2. **コードライセンス**: MIT Licenseを採用し、`LICENSE` を収録した。公開主体が確定したら、必要に応じて著作権表示の `MiRAGE contributors` を正式な権利者名へ変更する。
3. **引用**: TargetScan、Human Protein Atlas、MirGeneDB/miRBaseをREADMEや論文で引用する。詳細は `THIRD_PARTY_DATA.md` を参照する。

## 公開可否・必須性の整理

| 対象 | 元の場所・例 | 公開判断 | システム理解に最低限必要か | 理由・公開時の扱い |
| --- | --- | --- | --- | --- |
| 公開用README | `README.md` | 公開してよい | **必須** | 目的、入力、処理フロー、出力、デモ手順を説明する入口。 |
| 方法設計 | `METHOD_DESIGN.md` | **知財確認後のみ公開** | **必須** | MiRAGEの発明内容を最も詳しく開示する資料。特許を検討する場合は出願前に公開しない。 |
| Web UI | `public/` | 公開してよい | **必須** | 入出力項目と利用の流れが分かる。認証情報は含まれていない。 |
| API・解析エンジン | `server/app.py`, `server/analysis.py` | **知財確認後のみ公開** | **必須**（完全再現の場合） | 発明の実施内容を開示し得る。権利者・特許方針の確認後にMIT Licenseの対象として公開する。 |
| DBスキーマ | `sql/schema.sql` | 公開してよい | **必須** | miRBase ID、TargetScan family、発現、予測の関係を最短で示せる。 |
| 小型デモDB生成 | `scripts/init_db.py` | 公開してよい | **必須** | 外部データを含まない完全合成デモで動作の流れを確認できる。 |
| 組織対応表・小型入力例 | `data/tissues.tsv`, `data/demo_mirna_input.csv` | 公開してよい | **必須** | 起動と入力確認に必要。入力例は架空の`demo`識別子のみで、生物学的・個人・患者由来データを含まない。 |
| miRBase/TargetScan取込 | `scripts/fetch_reference_data.py` | 公開してよい | 推奨 | miRBase表記への統一、MirGeneDB互換、TargetScan照合の再現性を示す。取得データ本体は含めない。 |
| HPA取込・DB構築 | `scripts/import_hpa_expression.py`, `scripts/build_reference_db.py` | 公開してよい | 推奨 | 本番参照DBの再構築方法とデータ来歴を示す。取得元の引用・規約に従う。 |
| テストと極小fixture | `tests/` | 公開してよい | 推奨（信頼性には重要） | 合成ID・配列だけでmiRBase正規化とTargetScan直結を検証できる。 |
| 配備例 | `SERVER_CONFIG.md` | サニタイズ後のみ公開 | 任意 | このコピーはプレースホルダーのみ。実ドメイン、IP、利用者名、内部パス、連絡先を記入した版は公開前に再確認する。 |
| 本番SQLite DB | `data/reference.sqlite` | **公開しない方がよい** | 不要 | 約48 MB。第三者由来データと解析ジョブを含み得る。スクリプトで再構築させる。 |
| TargetScan/HPA/MirGeneDBの取得物 | `data/downloads/` | **同梱しない** | 不要 | 約1.3 GB以上。大容量で、再配布条件・引用・版管理を個別に扱う必要がある。URLから取得させる。 |
| HCT116実FASTQ | `data/demo/HCT116_miRNA.fastq` | **公開しない方がよい** | 不要 | 約2.3 GB。配布権、原データの利用条件、サンプル来歴を確認できるまで除外する。 |
| 利用者アップロード | 公開サーバーで受け取るFASTQ/CSV等 | **公開禁止** | 不要 | 未発表データ、個人・患者由来情報、共同研究データである可能性がある。 |
| 解析結果・状態 | `data/results/`, `analysis_state.json`, 出力CSV | **公開禁止を原則** | 不要 | 入力プロファイルや研究仮説を復元できる場合がある。公開用には合成例を別途生成する。 |
| 履歴・OS・キャッシュ | `.Rhistory`, `.DS_Store`, `__pycache__/`, `*.pyc` | 公開しない | 不要 | ローカル履歴、環境情報、不要なバイナリ。`.gitignore`で除外済み。 |
| MIT License | `LICENSE` | 公開する | **必須** | MiRAGEコードの利用・改変・再配布条件を明確にする。第三者データには適用されない。 |
| 第三者データ境界 | `THIRD_PARTY_DATA.md` | 公開する | **必須** | TargetScan/HPA等とMiRAGE独自処理の分離、取得方法、残る条件を明示する。 |
| 公開サービス・ゲート | `DEPLOYMENT_LEGAL_CHECKLIST.md` | 公開する | **必須** | ソース公開とウェブサービス運用を分け、未完了の法務・プライバシー・セキュリティ項目を示す。 |
| 秘密情報 | `.env`, APIキー、トークン、秘密鍵、証明書 | **公開禁止** | 不要 | 現時点のコード棚卸しでは実キーを検出していないが、公開直前に再スキャンする。 |

## 「概要だけ公開」する最低限セット

アルゴリズム本体まで公開できる場合は、次を最低限残します。

```text
README.md
LICENSE
METHOD_DESIGN.md
PUBLICATION_GUIDE_JA.md
THIRD_PARTY_DATA.md
DEPLOYMENT_LEGAL_CHECKLIST.md
public/
server/
sql/schema.sql
scripts/init_db.py
data/tissues.tsv
data/demo_mirna_input.csv
tests/
```

本番データの再現性も示すなら、これに `scripts/fetch_reference_data.py`、`scripts/import_hpa_expression.py`、`scripts/build_reference_db.py`、`SERVER_CONFIG.md` を加えます。この公開候補フォルダには、後者も収録済みです。

知財確認が終わるまでは、`server/analysis.py` と詳細な `METHOD_DESIGN.md` を除き、READMEの一般的な処理フロー、UI画像、合成入出力例、DB概念図だけに限定します。ただし、その形は「概要公開」であり、完全な再現可能公開ではありません。

## 公開直前チェック

```bash
python3 -m unittest discover -s tests -v
python3 scripts/init_db.py --db /tmp/mirage_public_demo.sqlite --reset --with-demo-data
rg -n -i --hidden \
  '(api[_-]?key|secret|password|credential|authorization|bearer|private[_-]?key)' .
```

- `LICENSE` の著作権表示と引用情報を最終確認する。
- Git履歴を新しく開始し、元の作業フォルダの履歴や削除済みデータを持ち込まない。
- `git status --ignored` でDB、download、result、FASTQが追跡されていないことを確認する。
- README記載のデータ版と取得URLを固定し、公開日を記録する。
- 公開前に所属機関の研究データ・職務発明・共同研究・知財・倫理規程を確認し、承認記録を残す。
- 公開ウェブサービスは、`DEPLOYMENT_LEGAL_CHECKLIST.md` の全ゲートが完了するまで非公開またはアクセス制限する。

## 論文・特許より先に公開する場合の判断

論文より先のGitHub公開は、著作権上はMITで可能でも、特許上は別問題です。一般公開されたコードや方法文書は先行技術になり得ます。日本には一定の新規性喪失例外がありますが、所定期間・証明手続が必要で、海外では自らの公開で権利を失う国もあります。したがって、特許可能性を残すなら「先に出願、後でGitHub公開」が安全な順序です。

- 特許庁「発明の新規性喪失の例外規定」: <https://www.jpo.go.jp/system/laws/rule/guideline/patent/hatumei_reigai.html>
- WIPO patent protection guidance: <https://www.wipo.int/en/web/patents/protection>

## HPAに含まれる第三者由来データについて

Human Protein Atlas自身が作成した、著作権の対象となるデータベース部分はCC BY 4.0です。ただしHPAは、TCGA、GTEx、Ensemblなど外部機関のデータも統合しており、HPAのCC BY 4.0がそれらの元データの利用条件を上書きするわけではありません。HPAも、外部データに別条件がある場合は利用者が確認・遵守する責任があると明記しています。

MiRAGEでは、特にcancer RNAファイルにTCGA由来の内容が含まれます。そのため公開版では、取得済みHPA/TCGAデータや生成済み本番DBをGitHubへ同梱せず、利用者が公式URLから取得するスクリプトだけを公開します。ウェブ画面と文書ではHPAを明示し、研究成果ではHPAおよび該当する元データを引用します。

- HPA licence and citation: <https://www.proteinatlas.org/about/licence>
- NCI guidance for using TCGA data: <https://www.cancer.gov/ccg/research/genome-sequencing/tcga/using-tcga-data>

この文書は技術的な公開整理であり、法的助言ではありません。
