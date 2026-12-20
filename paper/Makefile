all: color bw
bw:
	pdflatex -interaction=nonstopmode -jobname=report_bw main.tex >/dev/null; pdflatex -interaction=nonstopmode -jobname=report_bw main.tex >/dev/null
color:
	pdflatex -interaction=nonstopmode -jobname=report_color "\def\COLORFIGS{1}\input{main}" >/dev/null; pdflatex -interaction=nonstopmode -jobname=report_color "\def\COLORFIGS{1}\input{main}" >/dev/null
