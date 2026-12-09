# Makefile for the genomics PostgreSQL extension
MODULE_big = genomics
EXTENSION = genomics
DATA = genomics--1.0.sql
OBJS = genomics.o

PG_CONFIG ?= pg_config
PGXS := $(shell $(PG_CONFIG) --pgxs)
include $(PGXS)
