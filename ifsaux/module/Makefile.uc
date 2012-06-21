IFS	=	module.a

include ../build/config.free.$(ARCH)
include ../build/options.$(ARCH)

SOURCE	=\
distio.F90 ecsort.F90 mpl_abort_mod.F90 mpl_allgather_mod.F90 mpl_barrier_mod.F90 \
mpl_broadcast_mod.F90 mpl_buffer_method_mod.F90 mpl_comm_create_mod.F90 \
mpl_data_module.F90 mpl_end_mod.F90 mpl_init_mod.F90 mpl_message_mod.F90 \
mpl_module.F90 mpl_myrank_mod.F90 mpl_probe_mod.F90 mpl_recv_mod.F90 mpl_send_mod.F90 mpl_mpif.F90 mpl_tour_table_mod.F90 mpl_allreduce_mod.F90 \
mpl_ioinit_mod.F90 mpl_open_mod.F90 mpl_close_mod.F90 mpl_read_mod.F90 mpl_write_mod.F90 \
mpl_wait_mod.F90 parkind1.F90 parkind2.F90 strhandler.F90 \
yom_distributed_vectors.F90 yomgstats.F90 yommpi.F90 mpl_nproc_mod.F90 \
yomoml.F90

OBJECTS1	=	$(SOURCE:.F=.o)
OBJECTS2	=	$(SOURCE:.F90=.o)
OBJECTS = $(OBJECTS1) $(OBJECTS2)

.SUFFIXES:
.SUFFIXES:	.o .F .F90

.F.o :
	$(FC) -c $(FFLAGS) $(CP_OPT) $*.F
.F90.o :
	$(FC) -c $(FFLAGS) $(CP_OPT) $*.F90

all:	$(OBJECTS)
	touch module.a

clean:
	 \rm -f $(OBJECTS)
# DO NOT DELETE THIS LINE - used by make depend
distio.o: ../include/tsmbkind.h
distio.o: MPL_MODULE.mod PARKIND1.mod
ecsort.o: ../include/tsmbkind.h
ecsort.o: PARKIND1.mod STRHANDLER.mod
mpl_abort_mod.o: ../include/tsmbkind.h
mpl_abort_mod.o: MPL_DATA_MODULE.mod PARKIND1.mod
mpl_allgather_mod.o: ../include/tsmbkind.h
mpl_allgather_mod.o: MPL_BARRIER_MOD.mod MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod MPL_RECV_MOD.mod MPL_SEND_MOD.mod PARKIND1.mod
mpl_allreduce_mod.o: ../include/tsmbkind.h
mpl_allreduce_mod.o: MPL_BROADCAST_MOD.mod MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod MPL_RECV_MOD.mod MPL_SEND_MOD.mod PARKIND1.mod
mpl_barrier_mod.o: ../include/tsmbkind.h
mpl_barrier_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod PARKIND1.mod
mpl_broadcast_mod.o: ../include/tsmbkind.h
mpl_broadcast_mod.o: MPL_BARRIER_MOD.mod MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod MPL_RECV_MOD.mod MPL_SEND_MOD.mod PARKIND1.mod
mpl_buffer_method_mod.o: ../include/tsmbkind.h
mpl_buffer_method_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod PARKIND1.mod
mpl_comm_create_mod.o: ../include/tsmbkind.h
mpl_comm_create_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod PARKIND1.mod
mpl_data_module.o: ../include/tsmbkind.h
mpl_data_module.o: PARKIND1.mod
mpl_end_mod.o: ../include/tsmbkind.h
mpl_end_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod PARKIND1.mod
mpl_init_mod.o: ../include/tsmbkind.h
mpl_init_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod MPL_TOUR_TABLE_MOD.mod PARKIND1.mod
mpl_message_mod.o: ../include/tsmbkind.h
mpl_message_mod.o: MPL_ABORT_MOD.mod MPL_DATA_MODULE.mod MPL_MPIF.mod PARKIND1.mod
mpl_module.o: MPL_ABORT_MOD.mod MPL_ALLGATHER_MOD.mod MPL_ALLREDUCE_MOD.mod MPL_BARRIER_MOD.mod MPL_BROADCAST_MOD.mod MPL_BUFFER_METHOD_MOD.mod MPL_COMM_CREATE_MOD.mod MPL_END_MOD.mod MPL_INIT_MOD.mod MPL_MESSAGE_MOD.mod MPL_MYRANK_MOD.mod MPL_NPROC_MOD.mod MPL_PROBE_MOD.mod MPL_RECV_MOD.mod MPL_SEND_MOD.mod MPL_TOUR_TABLE_MOD.mod MPL_WAIT_MOD.mod
mpl_mpif.o: ../include/mpif.h
mpl_module.o: MPL_ABORT_MOD.mod MPL_ALLGATHER_MOD.mod MPL_BARRIER_MOD.mod MPL_BROADCAST_MOD.mod MPL_BUFFER_METHOD_MOD.mod MPL_COMM_CREATE_MOD.mod MPL_DATA_MODULE.mod MPL_END_MOD.mod MPL_INIT_MOD.mod MPL_MESSAGE_MOD.mod MPL_PROBE_MOD.mod MPL_RECV_MOD.mod MPL_SEND_MOD.mod MPL_WAIT_MOD.mod MPL_MYRANK_MOD.mod MPL_NPROC_MOD.mod MPL_IOINIT_MOD.mod MPL_OPEN_MOD.mod MPL_CLOSE_MOD.mod MPL_READ_MOD.mod MPL_WRITE_MOD.mod
mpl_ioinit_mod.o: ../include/tsmbkind.h
mpl_ioinit_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod
mpl_open_mod.o: ../include/tsmbkind.h
mpl_open_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_IOINIT_MOD.mod
mpl_close_mod.o: ../include/tsmbkind.h
mpl_close_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_IOINIT_MOD.mod
mpl_read_mod.o: ../include/tsmbkind.h
mpl_read_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_IOINIT_MOD.mod
mpl_write_mod.o: ../include/tsmbkind.h
mpl_write_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_IOINIT_MOD.mod
mpl_myrank_mod.o: ../include/tsmbkind.h
mpl_myrank_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod PARKIND1.mod
mpl_nproc_mod.o: ../include/tsmbkind.h
mpl_nproc_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod PARKIND1.mod
mpl_probe_mod.o: ../include/tsmbkind.h
mpl_probe_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod PARKIND1.mod
mpl_recv_mod.o: ../include/tsmbkind.h
mpl_recv_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod PARKIND1.mod
mpl_send_mod.o: ../include/tsmbkind.h
mpl_send_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod PARKIND1.mod
mpl_tour_table_mod.o: ../include/tsmbkind.h
mpl_tour_table_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod PARKIND1.mod
mpl_wait_mod.o: ../include/tsmbkind.h
mpl_wait_mod.o: MPL_DATA_MODULE.mod MPL_MESSAGE_MOD.mod MPL_MPIF.mod PARKIND1.mod
strhandler.o: ../include/tsmbkind.h
yom_distributed_vectors.o: ../include/tsmbkind.h
yom_distributed_vectors.o: MPL_MODULE.mod PARKIND1.mod
yomgstats.o: ../include/tsmbkind.h
yommpi.o: ../include/tsmbkind.h
yomoml.o: ../include/tsmbkind.h
DISTIO.mod: ./distio.o
ECSORT.mod: ./ecsort.o
MPL_ABORT_MOD.mod: ./mpl_abort_mod.o
MPL_ALLGATHER_MOD.mod: ./mpl_allgather_mod.o
MPL_ALLREDUCE_MOD.mod: ./mpl_allreduce_mod.o
MPL_BARRIER_MOD.mod: ./mpl_barrier_mod.o
MPL_BROADCAST_MOD.mod: ./mpl_broadcast_mod.o
MPL_BUFFER_METHOD_MOD.mod: ./mpl_buffer_method_mod.o
MPL_COMM_CREATE_MOD.mod: ./mpl_comm_create_mod.o
MPL_DATA_MODULE.mod: ./mpl_data_module.o
MPL_END_MOD.mod: ./mpl_end_mod.o
MPL_INIT_MOD.mod: ./mpl_init_mod.o
MPL_MESSAGE_MOD.mod: ./mpl_message_mod.o
MPL_MODULE.mod: ./mpl_module.o
MPL_MPIF.mod: ./mpl_mpif.o
MPL_MYRANK_MOD.mod: ./mpl_myrank_mod.o
MPL_NPROC_MOD.mod: ./mpl_nproc_mod.o
MPL_PROBE_MOD.mod: ./mpl_probe_mod.o
MPL_RECV_MOD.mod: ./mpl_recv_mod.o
MPL_SEND_MOD.mod: ./mpl_send_mod.o
MPL_TOUR_TABLE_MOD.mod: ./mpl_tour_table_mod.o
MPL_WAIT_MOD.mod: ./mpl_wait_mod.o
PARKIND1.mod: ./parkind1.o
PARKIND2.mod: ./parkind2.o
PROCEDURE.mod: ./yom_distributed_vectors.o
STRHANDLER.mod: ./strhandler.o
YOMGSTATS.mod: ./yomgstats.o
YOMMPI.mod: ./yommpi.o
YOMOML.mod: ./yomoml.o
MPL_IOINIT_MOD.mod: ./mpl_ioinit_mod.o
MPL_OPEN_MOD.mod: ./mpl_open_mod.o
MPL_CLOSE_MOD.mod: ./mpl_close_mod.o
MPL_READ_MOD.mod: ./mpl_read_mod.o
MPL_WRITE_MOD.mod: ./mpl_write_mod.o
YOM_DISTRIBUTED_VECTORS.mod: ./yom_distributed_vectors.o
