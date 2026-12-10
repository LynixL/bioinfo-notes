###test test test
==在某个目录启动 JupyterLab，等于创建了一个**以该目录为根**的 Web 工作空间：文件浏览器从这里起步，Notebook/Console/Terminal/编辑器都在同一个界面里协作==
Jupyter让人从linux的无鼠标操作回到了熟悉的操作习惯中，uploadfiles的操作也简单易上手地连通了windows文件夹体系和linux存储体系
并且jupyterlab的安装是相对于整个环境（env）的，但是启动确实相对于文件夹的
``` bash
conda activate bioinfo
cd ~/project
jupyter lab
```