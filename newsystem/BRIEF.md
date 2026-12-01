# 写作任务：选定新体系并撰写新论文

你在一个独立的 git worktree 里工作。

## 第一步：选体系并做新颖性论证（必须先完成）

1. 阅读两份独立调研报告：`_reviews/research-claude.md` 和 `_reviews/research-agy.md`，以及调研任务说明 `newsystem/RESEARCH.md`。
2. 上网核对两份报告中对决策最关键的文献（是否存在、内容是否如报告所述）。两份报告不一致时，以你核实的结果为准。
3. 选出一个体系：要求**文章的大部分内容在已发表文献中没有**，同时实验上可行。
4. 写 `newsystem/NOVELTY.md`：
   - 选定的体系和理由，以及没选其他推荐体系的原因；
   - 本文计划的每一条主要结论，对应的最接近已发表工作（含可核实链接）和本文的不同之处；
   - 哪些内容是已知的、只作为背景引用；
   - 最后一行写结论：`NOVELTY: PASS`（大部分主要结论未被发表）或 `NOVELTY: FAIL`（所有候选体系里大部分内容都已被做过）。
5. 如果是 `NOVELTY: FAIL`，**不要写论文**，把原因和建议写进 `_reviews/draft-notes.md`，然后直接创建 `_reviews/draft.done` 结束。

## 第二步：撰写论文（仅在 NOVELTY: PASS 时）

写一篇新论文 `newsystem/source/paper.tex`。可参考已有两个版本（只读）：光学 `循环/iteration 9/source/paper.tex`、超导微波 `microwave/source/paper.tex`。

1. **从选定体系的真实器件出发**：给出具体、自洽、量级合理的参数，说明每个参数如何实现、靠什么调控。参数要么引用核实过的文献，要么明确写成示例取值并说明理由。**不要编造实验数据或文献**。
2. **讲清物理含义**：自能、记忆核、储能时间、诱导损耗、端口加载率在该体系里对应什么物理过程。
3. **测量方案像该体系的真实实验**：用该领域标准的测量手段，逐项给出主要误差来源及其物理量级，并说明相对光学和超导微波版本的优劣。
4. **突出新颖之处**：引言和结论要清楚说明与 `NOVELTY.md` 中最接近工作的区别；已知内容作为背景引用，不当作贡献。
5. 理论推导（三频提取 Σ'(0)、平方劈裂、加载误差等）可以移植，但要改写成该体系的语言，并服务于物理问题；纯统计细节压缩或放附录。
6. 用该体系的参数重新做数值计算。脚本和数据放在 `newsystem/source/supplement/`，不要嵌入 `.tex`；图由脚本生成，放在 `newsystem/source/`。
7. 英文，REVTeX 4.2（`aps,pra,reprint`），参考文献用 `newsystem/source/refs.bib`。在 `newsystem/source/` 用 `latexmk -pdf -outdir=build paper.tex` 编译通过，无未解析引用。

## 规则

- 只在当前 worktree 内读写文件；不要运行 git commit / git push。
- 进度说明和自查清单写到 `_reviews/draft-notes.md`：选定体系、参数表及来源、哪些内容移植、哪些是新算的、尚存的不确定处。
- 全部完成后，最后一步创建空文件 `_reviews/draft.done`，否则流程会一直等待。
