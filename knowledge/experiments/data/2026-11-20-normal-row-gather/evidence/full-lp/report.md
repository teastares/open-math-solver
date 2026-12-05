# R186首批完整LP546

局部影子门只作准入；真实单算候选与C80及原HiGHS同期比较，质量/失败计分/三历史和两SGM/配对CI不变。

baseline: valid=182/182 quality=182/182 models=91/91 wallSGM10=0.103368494 numericSGM10=0.088674079

candidate: valid=182/182 quality=182/182 models=91/91 wallSGM10=0.103873743 numericSGM10=0.089070835

highs: valid=182/182 quality=182/182 models=91/91 wallSGM10=0.090258052 numericSGM10=0.076326719

原配对95%区间[1.0000195786223858, 1.0000953822473628]；首批门=False；三历史={'r179': {'baseline': 182, 'candidate': 182}, 'r180': {'baseline': 182, 'candidate': 182}, 'r182': {'baseline': 182, 'candidate': 182}}。

首批通过只允许另冻独立反序546，之后仍须原500；未通过则不得继续后阶段。当前标准C80、未默认采用。
