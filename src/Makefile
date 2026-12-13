# Makefile du TP Branch-and-Bound / Gurobi C++
# 1) Adapter GUROBI_HOME a votre installation (ex. make GUROBI_HOME=/Library/gurobi1400/macos_universal2).
#    GRB_VER (numero de la bibliotheque libgurobiXXX) est detecte automatiquement dans $(GUROBI_HOME)/lib :
#    il est ainsi toujours coherent avec GUROBI_HOME (melanger les deux provoque des "Undefined symbols").
# 2) make          compile bb_cflp.cpp en ./bb_cflp
#    make run      lance le programme sur l'instance didactique
# Si l'edition de liens echoue, repartir du Makefile fourni par Gurobi dans $(GUROBI_HOME)/examples/build.
UNAME := $(shell uname -s)
ifeq ($(UNAME),Darwin)
  GUROBI_HOME ?= /Library/gurobi1400/macos_universal2
else
  GUROBI_HOME ?= /opt/gurobi1400/linux64
endif
GRB_VER ?= $(shell ls $(GUROBI_HOME)/lib 2>/dev/null | sed -n 's/^libgurobi\([0-9][0-9]*\)\..*/\1/p' | head -1)
ifeq ($(GRB_VER),)
  $(error Bibliotheque libgurobiXXX introuvable dans $(GUROBI_HOME)/lib : verifier GUROBI_HOME)
endif
#GUROBI_HOME ?= C:\gurobi1400\win64

CXX      ?= g++
CXXFLAGS  = -std=c++17 -O2 -Wall -I$(GUROBI_HOME)/include
LDFLAGS   = -L$(GUROBI_HOME)/lib -lgurobi_c++ -lgurobi$(GRB_VER) -lm -Wl,-rpath,$(GUROBI_HOME)/lib

bb_cflp: bb_cflp.cpp
	$(CXX) $(CXXFLAGS) bb_cflp.cpp -o bb_cflp $(LDFLAGS)

run: bb_cflp
	./bb_cflp data/didactique.txt --trace

clean:
	rm -f bb_cflp results.csv gurobi.txt
