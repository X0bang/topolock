# 中文科研简报 —— 编译
#
#   make          编译出 main.pdf，并拷一份到上级目录当 report.pdf
#   make watch    改动即重编（latexmk -pvc）
#   make clean    删中间文件，保留 PDF
#   make cleanall 连 PDF 一起删
#
# 需要 xelatex。本机的 TeX Live 装在家目录，用前 source 一下环境脚本；
# 已经在 PATH 里的话 TEXENV 会被忽略。

TEXENV ?= $(HOME)/opt/texlive/env.sh
MAIN   := main
COPY_TO := ../report.pdf

SHELL := /bin/bash
LATEXMK = if [ -f "$(TEXENV)" ]; then source "$(TEXENV)"; fi; latexmk

.PHONY: all watch clean cleanall

all: $(MAIN).pdf

$(MAIN).pdf: $(MAIN).tex scireport.sty $(wildcard figs/*)
	@$(LATEXMK) -xelatex -interaction=nonstopmode $(MAIN).tex
	@if [ -n "$(COPY_TO)" ]; then cp -f $(MAIN).pdf $(COPY_TO); echo "copied -> $(COPY_TO)"; fi

watch:
	@$(LATEXMK) -xelatex -pvc $(MAIN).tex

clean:
	@$(LATEXMK) -c $(MAIN).tex >/dev/null 2>&1 || true
	@rm -f $(MAIN).xdv

cleanall: clean
	@rm -f $(MAIN).pdf
