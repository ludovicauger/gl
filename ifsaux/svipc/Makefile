
include ../build/config.fixed.$(ARCH)
include ../build/options.$(ARCH)

SRCC	=	svipc.c

OBJECTS=$(SRCC:.c=.o)

# Rules

.c.o:
	$(CC) -c $(CCFLAGS) $(CP_OPT) $<

OBJLIB	=	libsvipc.a

# Object library

$(OBJLIB):	$(OBJECTS)
	 -@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJECTS)

all:	$(OBJECTS)
