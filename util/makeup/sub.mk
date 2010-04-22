include $(CONFIGMK)
include $(DEFAULTS)
include $(CONFIG)

All:
	@set -e; \
	  lib=$(LIBDISK)/lib$(PROJ).a ; \
	  pwd; \
	  for d in $(SUBDIRS) ; do \
	    echo "  $(shell pwd)/$$d ..." ; \
	    $(MAKE) -C $$d -f $(MKFILE).$(PROJ) $(OPTS) \
		BASEROOT="$(BASEROOT)" \
		CMDROOT="$(CMDROOT)" \
		MAKE="$(MAKE)" \
		MKFILE=$(MKFILE) \
		PROJ=$(PROJ) \
		-j $(NPES) \
		CONFIG=$(CONFIG) \
		CONFIGMK=$(CONFIGMK) \
		LIB=$$lib \
		SRCDIR=$$d \
		; \
	  done ; \
	  $(RANLIB) $$lib || : ; \
	  ls -l $$lib 2>/dev/null || : 

clean tidy:
	@for d in $(SUBDIRS) ; do \
	  echo "  $@'ing $(shell pwd)/$$d ..." ; \
	  $(MAKE) -C $$d -f $(MKFILE).$(PROJ) $(OPTS) \
		BASEROOT="$(BASEROOT)" \
		CMDROOT="$(CMDROOT)" \
		MAKE="$(MAKE)" \
		MKFILE=$(MKFILE) \
		PROJ=$(PROJ) \
		CONFIG=$(CONFIG) \
		CONFIGMK=$(CONFIGMK) \
		$@ & \
	done ; wait
