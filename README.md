## 注意事项
---
### 分工
+ 请各位成员在issue里面查看分配给自己的issue（想干别人的活也可以）
---
### 规范
+ 在代码和报告前面写上author，虽然有git commit的记录，但还是可以清楚点
+ 统一文件名命名格式，为了防止各种问题，推荐使用英语，可以在代码头部进行详细功能介绍和注释
+ 将所有代码的n输入修改为命令行传递参数模式，可以使用test.sh一键测试
+ 确保保存文件只保存最终计算结果，一键测试脚本会将所有程序的标准输出保存在/test/output/中，所以不需要在result里包含性能测试的结果
+ 将所有代码的保存文件功能统一保存到./test/result/xxx.txt(和程序文件名称同名)中，方便最后数据验证
---
### git
+ 为了操作便利，放弃先branch再merge的流程，改为直接push到main中（毕竟不太会出现修改同一个文件的情况）
+ 但是注意！！！，千万不要强制推送（--force） ，每一次push之前一定要进行pull --rebase
+ git可以多次add，多次commit，一次push
+ 推荐执行`git config pull.rebase true`
---
### makefile
+ makefile已经添加，大家如果想要编译代码可以直接make+文件名称, 会在build文件夹内生成可执行文件。
+ 增添新代码的时候建议同时将编译指令放在makefile里面，可以参考一下里面的格式，or ask ai
+ utilities内有基础版本和特别优化版本，在最后进行性能测试的时候推荐使用，会加快计算时间
+ make all 会编译可以直接测试的版本
---
### utilities
+ `./utilities/change.sh improved` : 可以更换makefile版本，推荐直接使用默认的improved版本
+ `./utilities/test.sh`: 需要测试数据可以通过`DEFAULT_ARGS="1000"`修改
### Misc
```bash
# 开始工作前
git pull --rebase origin main

# 本地开发...
# 提交前再次同步
git pull --rebase origin main

# 解决冲突（如有）
git add .
git rebase --continue

# 提交并推送
git commit -m "描述"
git push origin main
```