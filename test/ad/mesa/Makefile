# File     : Makefile
# Purpose  : makefile for mesa subdir

# General make settings

export SH = /bin/bash
export MAKEFLAGS += --no-print-directory

# Variables

SUBDIRS = bcep spb spb-diag spb-qad spb-linear-interp rgb \
          rgb-isolate-gamma rgb-isolate-pi dcep

# Rules

test :
	@for DIR in $(SUBDIRS); do \
            make -C $$DIR; \
        done

build_ref :
	@for DIR in $(SUBDIRS); do \
            make -C $$DIR $@; \
        done

.PHONY: test build_ref
