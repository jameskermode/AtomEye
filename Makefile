all:
	$(MAKE) -f Makefile.atomeye

.DEFAULT:
	$(MAKE) -f Makefile.atomeye $@
