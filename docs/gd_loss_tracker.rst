GD_Loss_Tracker: shared losses and interpretation
==================================================

English
-------

Scope and state definitions
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Supply rooted gene trees, a rooted bifurcating species tree and a gene-to-species map.
A gene-tree root with other than two children stops the entire run before analysis.
Check the reported family and file. A binary root alone cannot verify its placement.

The module maps each inferred gene duplication (GD) onto the species tree and
traces its two child lineages through descendant nodes. A numeric state of 2, 1
or 0 indicates how many of those child lineages are represented along the mapped
path. Each child contributes at most one, even if it contains multiple genes of
the same species. These states are not observed gene copy totals.

**Formal edge states** in ``gd_loss_node_summary.tsv`` classify each directed
species-tree edge and unique ``(Tree ID, GD ID)`` event into three outcomes:

* ``P2_2`` (2→2): both represented GD child lineages are retained on the child edge.
* ``P2_1`` (2→1): two represented GD child lineages decrease to one.
* ``P2_0`` (2→0): two decrease directly to zero on one mapped path step, without
  an intervening state of 1. This does not prove simultaneous biological losses.
* Legacy ``1_0`` transitions are not emitted in formal ``gd_loss_node_summary.tsv``
  or ``gd_loss_events.tsv`` outputs; when legacy tables are read by
  ``GD_Loss_Visualizer``, ``P1_0``/``C1_0`` is warned about and never mapped to ``P2_2``.

Each decrease is one transition record. In particular, ``2_0`` contributes one
record rather than two lost-gene counts. For the illustrative path
``S20(2)->S19(1)->S18(1)->S17(0)``, the raw decreases are ``S19:2_1`` and
``S17:1_0``; S18 has no new decrease. ``S20(2)->S19(0)`` instead has one
``S19:2_0`` decrease. Node labels in these examples are illustrative and must be
checked against the numbered tree from the actual run.

**Terminal classification is a different object.** The column
``Species final loss type`` compares the two GD child subclades for one species:
``2_2`` means presence in both, ``2_1`` presence in one, and ``2_0`` absence from
both when that species is classifiable. Terminal ``2_0`` does not distinguish
2→0 from 2→1→0. There is no separate terminal ``1_0`` class. A species with
three genes in child A and one in child B is still terminal ``2_2``, not state 4.

GD detection thresholds
~~~~~~~~~~~~~~~~~~~~~~~

GD_Loss_Tracker detects duplications itself. ``--gd_support``,
``--subclade_support``, ``--dup_species_proportion``, ``--dup_species_num`` and
``--deepvar`` have the same meaning as in GD_Detector (defaults 50, 0, 0, 2, 1).
Use the same values in both modules when their results are reported together;
otherwise the two tools describe different event sets. ``GD ID`` is a running
number within each module; join tables on ``Tree ID`` + ``GD node`` (the
gene-tree node name, also written by GD_Detector as ``gd_node``).

Selecting a GD origin with --gd_node
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``--gd_node "SpeciesA,SpeciesB"`` selects GD events mapped **exactly to the
MRCA** of those two species and then traces the selected events through their
descendants. It does not select every GD below that ancestor, every path passing
through it, or every loss occurring there. Supply two names exactly as present
in the input species tree; quote the argument if a name contains spaces. Repeat
``--gd_node`` to select the union of several origin nodes. Generated S-node IDs
such as ``S20`` are not accepted by this option.

GD_Loss_Tracker also accepts ``--mrca_node`` as an alias for ``--gd_node``.

Check the log's exact-MRCA message and the output ``GD burst node`` values.
A pair that is not of the form ``SpeciesA,SpeciesB`` or names a species that is
not in the species tree stops the run before any output (exit code 2), also when
other pairs are valid; the requested restriction is never dropped silently.

This filter does not apply GD_Detector strict-event matching or any paper-specific
selection. A restricted rerun need not reproduce the event count of an independently
filtered dataset. To retain an already selected event set, filter its existing
CSV by ``GD burst node`` and keep its original Tree/GD identities.

Shared losses
~~~~~~~~~~~~~~~~~~

Parsimony
    For each GD and transition type separately, collect species whose raw paths
    contain that type. Cover that affected set with maximal species-tree clades
    for which every descendant species is affected. Apply the internal-node
    support gates below and assign the type to each accepted clade root.
    The node summary counts each ``Tree ID + GD ID + Node + Type`` once.
    Species are grouped by transition type *and* by the GD copy that was lost
    (child A, child B, or both for ``2_0``), so two species that each lost a
    different copy are never merged: their common ancestor still carried both
    copies. With this grouping each accepted clade root is the node where that
    copy disappears from all its descendants.
    This is the implementation's clade-cover rule, not a general optimum over
    all possible evolutionary histories. Its assignments need not coincide with
    the first raw path decrease; ``GD loss pattern`` reflects those assignments.

For example, a shared ancestral decrease affecting 19 descendants contributes
one event with ``N affected species`` equal to 19. The event-level ``GD loss node``
summarizes first raw decreases. It can differ from the clade assignments in
``GD loss pattern``.

Reviewing topology conflicts
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The optional ``--ils_check`` adds ``Loss check`` and ``Check note`` to the species and event tables.
It leaves the assignments and figures unchanged. Treat the flags as prompts for inspection.

* ``multiple_effective_copies`` indicates extra same-side lineages after counting each
  maximal single-species subtree once. ``outside_gene`` identifies a same-species gene
  outside this GD in the region reached before crossing the next accepted ancestral GD.
* ``nested_same_level`` marks losses under an inner GD at the same species node as an accepted
  ancestor. ``absent_from_family`` alone supplies no evidence of topology conflict.
* An event is marked ``conflict`` for a nested GD or if all observed affected species
  have conflicts. With conflicting and nonconflicting observations it is ``mixed``.
  Without observations it is ``unobserved`` unless the GD is nested. Otherwise it is
  ``no_conflict``. Species retaining both daughters have status ``not_applicable``.
* For ``1_0``, a disputed preceding loss adds ``prior_2_1`` and the event is marked
  ``upstream_conflict`` unless it already has a direct conflict. A missing preceding
  assignment, for example after a support filter, adds ``prior_not_assigned``.
  All flags are computed before endpoint selection.

Incomplete lineage sorting, additional duplications and tree error can produce similar
patterns. A single missing gene may still look exactly like a real loss.

Parsimony support gates
~~~~~~~~~~~~~~~~~~~~~~~

* ``--parsimony_min_support_species`` (default 2) sets the minimum affected-species
  count for internal candidate nodes. Terminal assignments are exempt.
* A candidate that fails the gate is skipped; it is not recursively re-expanded
  after rejection (re-expansion splits one ancestral loss into terminal ones; on
  simulated families it lowered precision from 0.98 to 0.47).

Endpoint and missing-data policies
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``--target_species SP`` keeps output rows and paths ending in SP; repeat for several
species. Transition inference is performed before this filter, so a restricted
export is not a fresh parsimony inference on only those terminal species.

By default (``--include_unobserved_species``), a species
absent from the entire gene family is classified from GD-child presence and marked
``Species in family`` = ``no``. With ``--no-include_unobserved_species`` it receives
terminal ``NA`` instead. Its numeric path remains visible even if it ends in 0.
Numeric paths can still contribute to loss assignments and first decreases. Missing annotations and tree uncertainty can mimic loss.

Outputs and cumulative histories
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``gd_loss.csv``
    One row per selected event/species record. Includes Tree/GD identities,
    ``GD burst node``, event-level ``GD loss node`` and ``GD loss pattern``, support,
    species, A/B gene lists and observed gene counts, terminal classification,
    path-expanded numeric columns, and ``GD loss path``. Event-level pattern
    strings deduplicate internal-node/type pairs and are repeated on species rows;
    use the node summary to count transitions.

    Copy-resolved columns (after ``Species final loss type``). ``A`` and ``B``
    are the two GD child lineages listed in ``GD subclade A genes`` and
    ``GD subclade B genes`` of the same row (A = first child of the GD node in the
    rooted input tree). The labels are local to one GD: do not compare or sum
    ``A`` across GD events; use the gene IDs instead.

    * ``Lost copy``: terminal state of the species: ``none`` (both copies kept),
      ``A``, ``B``, ``AB`` (both lost) or ``NA`` (species absent from the family
      and ``--no-include_unobserved_species``).
    * ``Retained copy path``: the numeric path with the copies present at each
      node, e.g. ``S17(AB)->S6(B)->ARA(B)``; ``-`` means neither copy.
      The number of letters equals the numeric state of ``GD loss path``.
    * ``GD loss pattern by copy``: ``GD loss pattern`` with the lost copy, e.g.
      ``S6:2_1[A]``; internal nodes only, like ``GD loss pattern``.

``gd_loss_events.tsv``
    One row per copy-resolved ``2_1`` or ``2_0`` loss event (``Tree ID + GD ID + Loss node + Loss
    type + Lost copy``), taken from the same assignments as the
    node summary and including terminal-species events. Columns: ``Count mode``,
    ``Loss node``, ``Loss type``, ``Lost copy``, ``Retained copy`` (``-`` for
    ``2_0``), ``N affected species``, ``Affected species``,
    ``Affected species absent from family`` (the subset missing from the family)
    and ``Retained copy genes`` (genes of the retained copy in affected species
    for ``2_1``). The number of rows per node and type equals the corresponding
    count in ``P2_1`` and ``P2_0``.

``gd_loss_node_summary.tsv``
    Strict seven-column header: ``Node``, ``Mode``, ``GD event count`` (distinct
    Tree/GD origins born at that node), ``Node loss count`` (``P2_1 + P2_0``),
    ``P2_2``, ``P2_1``, ``P2_0``. The root has no incoming edge
    (``P2_2 = P2_1 = P2_0 = 0``). ``GD_Loss_Visualizer`` reads this table first
    to render per-node ``P2_2``/``P2_1``/``P2_0`` pie charts and legends.

``numed_sptree.nwk``
    The numbered species tree used to interpret the output labels. Generated
    numbering must not be assumed identical across different input trees.

A cumulative history of a fixed GD set is a **downstream summary**.
Select an explicit event set,
read each numeric path, and deduplicate by Tree/GD/target node after checking
repeated species paths agree. A state of 1 inherited from a parent remains 1,
without a new loss. If subdividing state 0 into direct 2→0 versus earlier
2→1→0 histories, inspect the preceding path states and document the policy for
``NA``. Such categories are histories, not adjacent-branch transitions. Their
total equals the selected GD count only when every selected GD has a consistent
state at the target node. The full gene-tree topology requires the original
rooted Newick tree; it cannot be reconstructed from the loss table alone.

Interpreting a flagged loss
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Check the original gene tree and the coverage of the affected species.
A total gene count can help identify extra copies, but it cannot label a
lost daughter or locate the loss on the species tree. When both daughters
are missing, inspect the path to distinguish a direct drop from two successive
losses. A warning on either step warrants review of the whole path.

Examples
~~~~~~~~

This example keeps the GDs at the
MRCA of PHA and ARD (the legume node of the bundled species tree):

.. code-block:: bash

    PhyloTracer GD_Loss_Tracker \
      --input_GF_list example_data/12_GD_Loss_Tracker/GF_ID2path.imap \
      --input_sps_tree example_data/12_GD_Loss_Tracker/sptree.nwk \
      --input_imap example_data/12_GD_Loss_Tracker/gene2sps.imap \
      --gd_node "PHA,ARD" \
      --output_dir loss_parsimony

Keep each node-summary TSV next to its own CSV when using GD_Loss_Visualizer;
the visualizer reads the adjacent table for node counts.

中文译文
--------

状态和转换的含义
~~~~~~~~~~~~~~~~

输入为已定根的基因树、已定根的二叉物种树及基因与物种的对应表。
任一基因树的根不是二分叉时，程序在分析前终止整批任务，并提示家族和文件。
根有两个子支不能证明其生物学位置正确。

每个 GD 有两个子谱系。路径中的 0/1/2 表示映射后有几个子谱系被表示，
不是实际基因条数；同一子谱系即使含多个同物种基因，也最多贡献 1。

* ``P2_2`` （2→2 保留）：两个子谱系在当前子边上均被保留。
* ``P2_1`` （2→1 丢失）：两个子谱系减少到一个。
* ``P2_0`` （2→0 丢失）：两个子谱系直接变为 0，中间没有状态 1。这是映射路径的
  一步下降，不证明两个生物学丢失同时发生。
* 旧版 ``1_0`` 不再出现在正式 ``gd_loss_node_summary.tsv`` 和 ``gd_loss_events.tsv`` 中；
  ``GD_Loss_Visualizer`` 兼容读取旧表时会发出警告，且绝不将 ``P1_0``/``C1_0`` 映射为 ``P2_2``。

每次下降计一条转换记录，``2_0`` 不按丢失两份基因加 2。
示例 ``S20(2)->S19(1)->S18(1)->S17(0)`` 在 S19 有 ``2_1``、
在 S17 有 ``1_0``，S18 没有新增下降。示例节点编号仅作说明。

终端列 ``Species final loss type`` 是另一种分类：``2_2`` 表示该物种在
两个 GD 子支都有基因，``2_1`` 表示只在一个子支有基因，``2_0`` 表示在
可分类的前提下两个子支均未观察到基因。终端 ``2_0`` 不区分直接 2→0
还是先 2→1 再 1→0，终端分类也没有独立的 ``1_0`` 类别。
例如 A 子支有 3 个、B 子支有 1 个基因，终端分类仍是 ``2_2``。

指定 GD 起源节点
~~~~~~~~~~~~~~~~

``--gd_node "物种A,物种B"`` 保留 GD 起源恰好映射在这两个物种 MRCA
上的事件，再追踪这些事件后代的路径。它不是筛选该节点的所有后代 GD、
经过该节点的所有路径，也不是筛选在该节点发生的 loss。
使用输入树中的准确物种名；名称含空格时对整个参数加引号。
可以重复指定以保留多个起源节点的并集，不接受直接输入 ``S20``。

GD_Loss_Tracker 也接受 ``--gd_node`` 的别名 ``--mrca_node``。
检查日志中的 EXACT MRCA 信息和结果中的 ``GD burst node``。
任何一个格式不对、或含物种树中不存在的物种的物种对都会使程序在输出前
停止（退出码 2），即使其他物种对有效；不会静默放弃所要求的限制。

指定节点不会自动采用 GD_Detector strict 匹配或论文使用的额外筛选。
若要保持既有事件集，直接在其 CSV 中按 ``GD burst node`` 筛选，并保留原
Tree/GD 标识，比重跑后假定数量相同更可靠。

共享丢失计数
~~~~~~~~~~~~

简约法
    对每个 GD、每种转换类型，找出原始路径出现过该转换的物种集合；
    用所有后代物种均属于该集合的最大完整类群覆盖它。
    通过内部节点支持门槛后，将转换分配到类群根；节点表按
    ``Tree ID + GD ID + Node + Type`` 去重，每个组合计一次。
    分组同时按转换类型和"丢失的是哪个 GD 拷贝"（子支 A、子支 B，``2_0`` 为两者）；
    两个物种若各自丢失不同拷贝，不会被合并，因为它们的共同祖先仍保留两个拷贝。
    这是当前实现的类群覆盖规则，不代表穷举所有演化历史后的全局最优。
    分配节点不一定等于原始路径第一次下降的位置。

若一个 GD 的 19 个后代物种共享同一次符合条件的祖先丢失，该节点计 1 次，
事件表的 ``N affected species`` 为 19。
``GD loss node`` 另由原始路径首次下降推得，不保证与简约 pattern 节点相同。

拓扑冲突检查
~~~~~~~~~~~~

可选参数 ``--ils_check`` 在物种表和事件表增加 ``Loss check`` 与 ``Check note``。
程序先检查同侧多个有效谱系、局部额外基因和映射到同一节点的嵌套复制，再筛选输出物种。
只有部分可观察物种存在冲突时记为 ``mixed``。全家族未观察到该物种本身不构成拓扑冲突。
连续丢失的后一步若受前一步冲突影响，需回看两步的原始证据。结果保留所有原始事件。
额外复制和树误差也能产生类似信号，单凭标记不能确诊不完全谱系分选。

支持参数、缺失值及输出
~~~~~~~~~~~~~~~~~~~~~~

* ``--parsimony_min_support_species`` 默认 2，只限制内部候选节点，终端豁免。
  未达到门槛的候选会被跳过，不再拆回终端。只有受影响的完整类群可以合并。
* ``--target_species`` 在每个事件推断完成后筛选输出终点，不会在仅保留的
  物种集合上重新做一次简约推断。
* 默认（``--include_unobserved_species``）整个家族均未观察到的物种
  按 GD 子支有无基因分类，并标记 ``Species in family`` = ``no``；
  ``--no-include_unobserved_species`` 将其标为 ``NA``，保留数值路径，
  数值路径仍然可以参与丢失计数。
  仅凭基因树缺失和路径终点为 0 无法证实生物学丢失。

``gd_loss.csv`` 保存每个事件/物种的 A/B 基因、终端分类和路径；事件级
``GD loss pattern`` 是内部节点/类型的去重字符串，会重复写在物种行上，
不能跨行简单计数来代替节点表。
另有三列记录丢失的是哪个拷贝（A/B 即同一行 ``GD subclade A/B genes``，
A 为输入有根树中 GD 节点的第一个子支；A/B 只在同一个 GD 内有意义，
跨 GD 比较请用基因 ID）：``Lost copy``（none/A/B/AB/NA）、
``Retained copy path``（如 ``S17(AB)->S6(B)->ARA(B)``，``-`` 表示两拷贝均无）、
``GD loss pattern by copy``（如 ``S6:2_1[A]``，仅内部节点）。
``gd_loss_events.tsv`` 每行一个按拷贝区分的 ``2_1`` 或 ``2_0`` 丢失事件（含终端物种），列出
丢失节点、类型、丢失拷贝、保留拷贝、受影响物种、其中整个家族缺失的物种
及保留拷贝的基因。每个节点、类型的行数等于对应的 ``P2_1`` 和 ``P2_0``。
``gd_loss_node_summary.tsv`` 严格包含 7 列：``Node``、``Mode``、``GD event count``、
``Node loss count``（等于 ``P2_1 + P2_0``）、``P2_2``、``P2_1``、``P2_0``（根节点无入边，三项均为 0）。
``GD_Loss_Visualizer`` 优先读取该表绘制 ``P2_2/P2_1/P2_0`` 节点饼图与图例。
``numed_sptree.nwk`` 保存对应节点编号，不同输入树的编号不保证可互换。

固定事件集在各节点的“累计历史”需要下游额外汇总。先固定事件集，
再按 Tree/GD/目标节点去重，并检查重复物种
路径一致。继承的状态 1 不等于当前分支又发生一次丢失；把状态 0 细分为直接
2→0 或曾经过 1 的历史时，需读此前路径并声明 NA 政策。
只有每个事件在该目标节点都有一致状态时，分类和才等于固定事件集大小。
完整基因树拓扑仍需原始定根 Newick，不能仅靠 Tracker 表重建。

如何复核冲突
~~~~~~~~~~~~

请核对原始基因树和受影响物种的基因覆盖情况。基因总数可以提示额外拷贝，
但单靠总数无法确定丢失的子支及其在物种树上的位置。两条子支均缺失时，
应检查整条路径，区分直接丢失和连续两次丢失。任一步有冲突都需复核整条路径。
