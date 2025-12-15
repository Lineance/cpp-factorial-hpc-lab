## 注意事项

+ 请各位成员在issue里面查看分配给自己的issue（想干别人的活也可以）

+ 建议在代码和报告前面写上author，虽然有git commit的记录，但还是可以清楚点
+ 建议统一文件名命名格式，为了防止各种问题，推荐使用英语，可以在代码头部进行详细功能介绍和注释

+ 为了操作便利，放弃branch再merge的流程，改为直接push到main中（毕竟不太会出现修改同一个文件的情况）
+ 但是注意！！！，千万不要强制推送（--force） ，每一次push之前一定要进行pull --rebase
+ git可以多次add，多次commit，一次push

+ 增添新代码的时候建议同时将编译指令放在makefile里面，可以参考一下里面的格式

## 参考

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