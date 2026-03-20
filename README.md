# MIM-Width 判定アルゴリズム

与えられたグラフの **mim-width（最大誘導マッチング幅）** が 1 以下かどうかを判定する Python プログラムです。mim-width が 1 以下の場合、証拠となる根付き二分分解木を出力します。

## アルゴリズムの概要

1. グラフ中のすべての **誘導 2K2**（誘導マッチングサイズ 2）を列挙
2. 各頂点部分集合 S に対して、カット (S, V\S) の mim 値が 1 以下かどうかをビットマスクで計算
3. **部分集合 DP** により、mim-width ≤ 1 の分解木が存在するかを判定
4. 存在する場合、分解木を復元・検証して出力

## 必要環境

- Python 3.x

外部ライブラリは不要です。

## 使い方

```bash
python3 mim_width.py <入力ファイル>
```

### 入力形式

```
n m
u1 v1
u2 v2
...
um vm
```

- 1 行目: 頂点数 `n`、辺数 `m`
- 以降 `m` 行: 各辺の両端点（**1-indexed**）

### 入力例（パスグラフ P4）

```
4 3
1 2
2 3
3 4
```

### 出力例

```
Graph: n=4, edges=3
Induced 2K2 pairs: 0
Yes: mim-width <= 1

Decomposition tree:
Node({1, 2, 3, 4})
  Node({1, 3, 4})
    Node({1, 4})
      Leaf(1)
      Leaf(4)
    Leaf(3)
  Leaf(2)

Verifying decomposition tree...
Verification passed: all cuts have mim <= 1
```

mim-width が 1 より大きい場合は `No: mim-width > 1` と出力されます。

## サンプルグラフ

`examples/` ディレクトリにテスト用のグラフファイルが含まれています。

| ファイル | グラフ | mim-width ≤ 1 |
|---|---|---|
| `path4.txt` | パスグラフ P4 | Yes |
| `cycle5.txt` | サイクルグラフ C5 | Yes |
| `two_k2.txt` | 2K2（辺 2 本の誘導マッチング） | Yes |
| `k4.txt` | 完全グラフ K4 | Yes |
| `tree6.txt` | 6 頂点の木 | Yes |
| `petersen.txt` | ペーターセングラフ | No |
| `grid3x3.txt` | 3×3 グリッドグラフ | No |

## 制限事項

ビットマスクを用いた全列挙アルゴリズムのため、頂点数が多いグラフ（目安: n > 20 程度）には適しません。計算量は O(3^n) です。

## ライセンス

MIT License
