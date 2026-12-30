# 既存の経済側証明との比較と再実行

[今回の帰着](TRANSFER.md) は、既存の定理をそのまま受け入れるかどうかにかかわらず、必要な論法をこのフォルダ内に記した。達成、正準判定、買い手の等号、活性化の部分縮小など、先行の論法を利用した箇所では各文書から元の議論にリンクした。従って、**ここでの再実行は主証明の入力ではない**。新しい帰着の独立な監査でもない。

## 1　何が継承入力だったか

[noon25-economics 定理A](../noon25-economics/PROOF.md) は、活性化、接触、正費用の利潤の低下の排除を用い、一般の達成組を階段の最小点に対応させている。段数が有限でも、買い手の支持点数制限を置かない一意性には、元の任意の買い手に対する等号の議論が必要である。

今回の主経路では [補題 I](ACTIVATION.md) の非根の上端評価を根と分離し、低費用の利得と部分縮小を [別の被覆](INACTIVE-BOX.md) に組み込んだ。[接触](CONTACT.md) は有理数の18区間で検査した。最初の利潤低下は [二つの変分](PLATEAU.md) で排除した。このため、以下の古いプログラムも、それらのログも入力ファイルとして必要としない。

## 2　構造に関する以前の検査

[replay.py](replay.py) は先行資料を読み、全てのコンパイルと実行を新しい作業ディレクトリで行う。引数なしの実行で次の11件を調べる。[実行記録](logs/structure.txt) の各ハッシュは変更前の元ソースについての SHA-256 である。

* [teamB_localization](../bellam-three-cost-welfare/unified-k/wave3/teamB_localization) の Python 7本は元のスクリプトを実行した。
* 同ディレクトリの first_global、top_floor、decline の3本では、元の判定式を保ち、区間演算と対数比をこちらの [interval.hpp](interval.hpp) に差し替えた。指数の近似を用いる積分など、経済側の各不等式は元のままである。調べた節点は順に 11,181,047、11,001,893、10,255,577。
* [verify_order_split_all_finite.cpp](../bellam-three-cost-welfare/unified-k/all-finite-active-replay/verify_order_split_all_finite.cpp) は元のまま C++17 で再ビルドし、30分割を一度ずつ実行した。計 12,413,588 節点。

## 3　以前の活性化検査

[uniform-activation](../bellam-three-cost-welfare/unified-k/general-lab/uniform-activation/PROOF.md) の run.py、cover.cpp、arith.h、lowgain.h だけを空のサブディレクトリにコピーした。過去の results.json はコピーせず、2プロセスで再計算する。保存した [実行出力](logs/activation.txt) は直接 run.py を実行した形式。[JSON](logs/activation.json) はその実行で生成したものである。再現用の replay.py は先頭に4本のハッシュ、末尾に再読込検査の結果も追加する。並列実行の出力順や秒数は一致する必要がない。

[audit_replays.py](audit_replays.py) は11件のファイルと手順の対応、30分割の個数、活性化のソースの結合ハッシュとフラグ、表示値と JSON の一致を検査する。両帯で横軸が \([.226,2.72]\) を覆い、縦軸が \([0,3.95]\)、\([3.95,4.54362]\) となること、各区画の合格・葉数の整合も検査する。この再読込検査と、実際の全箱の再計算は異なる。

## 4　再現

この追加実験に限り、同じ親ディレクトリの先行資料と clang++ も必要。既存のコードに書き込まない。

    python3 -B replay.py >logs/structure.txt
    python3 -B replay.py --activation 2 >logs/activation.txt
    python3 -B audit_replays.py >logs/replays_check.txt

全体に数時間を要する。今回の定理1–3だけを検証するときは [run.sh](run.sh) を使う。
