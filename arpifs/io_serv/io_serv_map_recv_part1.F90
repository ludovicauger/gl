SUBROUTINE IO_SERV_MAP_RECV_PART1(YDIOS,KSIZEL,KSIZEG,YDFLDSC,PTSTEP,KTAG,YDIOSMPP,&
                          & KDOM_TYPE,PIOPROC1,PIOPROC2,PTIME)

!**** *IO_SERV_MAP_RECV_PART1*  - Prepare field distributions on IO tasks

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 18-02-2014


USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK

USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_RECV_PLAN

USE IOFLDDESC_MOD      , ONLY : IOFLDDESC,          &
                              & NIOFLDDESC_SIZE,    &
                              & IOFLDDESC_FREEZE

USE YOMIO_SERV         , ONLY : IO_SERV

USE IOMULTIBUF_MOD     , ONLY : IOMULTIBUF

USE YOMIO_SERV_HDR     , ONLY : NIO_SERV_HDRG_SIZE,     &
                              & NIO_SERV_HDR_IDOM_MDL,  &
                              & NIO_SERV_HDR_TYPE_RFL,  &
                              & IO_SERV_FREEZE_HDRG,    &
                              & IO_SERV_HDRG

USE YOMMP0             , ONLY : MYPROC, NPRINTLEV
USE YOMLUN             , ONLY : NULOUT

USE MPL_MPIF           , ONLY : MPI_REQUEST_NULL

IMPLICIT NONE

TYPE (IO_SERV),           INTENT (INOUT)           :: YDIOS           ! IO server
INTEGER (KIND=JPIM),  INTENT (IN)                      :: KSIZEL ! local size
INTEGER (KIND=JPIM),  INTENT (IN)                      :: KSIZEG ! global size
TYPE (IOFLDDESC),         INTENT (IN)              :: YDFLDSC (:)     ! Field descriptors
TYPE (IO_SERV_RECV_PLAN), INTENT (INOUT)           :: YDIOSMPP        ! Distribution plan
REAL (KIND=JPRB),         INTENT (IN)              :: PTSTEP          ! timestep
INTEGER (KIND=JPIM),      INTENT (IN)              :: KTAG            ! Tag
INTEGER (KIND=JPIM),      INTENT (IN),    OPTIONAL :: KDOM_TYPE       ! Domain type (model/fullpos)
REAL (KIND=JPRB),         INTENT (IN),    OPTIONAL :: PIOPROC1        
REAL (KIND=JPRB),         INTENT (IN),    OPTIONAL :: PIOPROC2        
REAL (KIND=JPRB),         INTENT (IN),    OPTIONAL :: PTIME

#include "io_serv_make_chunks.intfb.h"
#include "io_serv_dist_flddesc.intfb.h"
#include "io_serv_hdr1_init.intfb.h"
#include "io_serv_hdr2_init.intfb.h"
#include "io_serv_send_mdl.intfb.h"
#include "io_serv_recv_mdl.intfb.h"
#include "abor1.intfb.h"

INTEGER (KIND=JPIM)              :: IJIO           ! IO server rank index
INTEGER (KIND=JPIM)              :: INIO           ! Number of IO ranks involved

INTEGER (KIND=JPIM)              :: IHDRS          ! Header size
INTEGER (KIND=JPIM)              :: IFDCS          ! Field descriptor size
INTEGER (KIND=JPIM)              :: IFDCP          ! Header padding
INTEGER (KIND=JPIM)              :: IHDRE          ! Extra lines for header
INTEGER (KIND=JPIM)              :: IMDLP          ! Local number of points

INTEGER (KIND=JPIM)              :: IFNUM          ! Number of fields
INTEGER (KIND=JPIM)              :: JFLDG          ! Global field counter
INTEGER (KIND=JPIM)              :: JFLDI          ! Field index on IO proc
INTEGER (KIND=JPIM)              :: IDOM_TYPE
INTEGER (KIND=JPIM), POINTER     :: IPRIO  (:)     ! IO server ranks
TYPE (IOMULTIBUF),   ALLOCATABLE :: YLBUFF (:)     ! Field descriptor only
TYPE (IOMULTIBUF),   ALLOCATABLE :: YLBUFH (:)     ! Global header only
INTEGER (KIND=JPIM), POINTER     :: IFLDN  (:)     ! Number of fields per IO server rank
TYPE (IO_SERV_HDRG)              :: YLHDR 

INTEGER (KIND=JPIM)              :: IIO_FLDSC_MIN  ! Min IO rank to send field descriptors
INTEGER (KIND=JPIM)              :: IIO_FLDSC_MAX  ! Max IO rank to send field descriptors

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_SERV_MAP_RECV_PART1',0,ZHOOK_HANDLE)

IFNUM = SIZE (YDFLDSC)
YDIOSMPP%IFNUM = IFNUM

IF (IFNUM == 0) THEN
  IF (LHOOK) CALL DR_HOOK('IO_SERV_MAP_RECV_PART1',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! Init header 1

CALL IO_SERV_HDR1_INIT(YDIOS,YDHDRS=YLHDR%YH1,PTSTEP=PTSTEP,PTIME=PTIME)

IF (PRESENT (KDOM_TYPE)) THEN
  IDOM_TYPE = KDOM_TYPE
ELSE
  IDOM_TYPE = NIO_SERV_HDR_IDOM_MDL
ENDIF

YLHDR%YH1%NTYPE = NIO_SERV_HDR_TYPE_RFL
YLHDR%YH1%IDOM  = IDOM_TYPE

! Init header 2

CALL IO_SERV_HDR2_INIT (YDIOS, KSIZEL, KSIZEG, YDFLDSC(1)%LSPEC, &
                      & YLHDR%YH1%IDOM, YLHDR%YH2)

YLHDR%YH2%IHASFLDSC = 1
YLHDR%YH2%ITAG      = KTAG

! Plan distribution of fields on IO procs

CALL IO_SERV_MAKE_CHUNKS (KNVG_B=YDIOS%NPROC_IO, KNVG_A=IFNUM,&
                        & KVAL_B=IPRIO, KNVL_B=IFLDN,&
                        & P1VG_B=PIOPROC1, P2VG_B=PIOPROC2)

INIO = SIZE (IPRIO)

IF (NPRINTLEV > 0) THEN
  DO IJIO = 1, INIO
    WRITE (NULOUT, '("IO_SERV_MAP_RECV_PART1: MODEL TASK ",I6,&
   &" WILL RECV ",I6," FIELDS FROM IO TASK ",I6," WITH TAG ",&
   &I6)') MYPROC, IFLDN (IJIO), IPRIO (IJIO), KTAG
  ENDDO
ENDIF

CALL IO_SERV_DIST_FLDDESC (YDIOS, YLHDR, INIO, IIO_FLDSC_MIN, IIO_FLDSC_MAX)

! Compute header & data dimensions

IFDCS = NIOFLDDESC_SIZE

IMDLP = YLHDR%YH2%NSIZEL
IHDRS = NIO_SERV_HDRG_SIZE

IFDCP = MODULO (IFDCS-IHDRS, IFDCS)
IHDRE = (IHDRS+IFDCP)/(IFDCS)

IF (IHDRS+IFDCP /= IFDCS * IHDRE)&
& CALL ABOR1 ('IO_SERV_MAP_RECV_PART1: IHDRS+IFDCP /= IFDCS * IHDRE')


! Allocate descriptors & buffers

ALLOCATE (YDIOSMPP%ZLBUFD (IMDLP, IFNUM), YDIOSMPP%IREQD (INIO))
ALLOCATE (YDIOSMPP%YLBUFA (INIO), YDIOSMPP%IREQA (INIO))

YDIOSMPP%IREQD = MPI_REQUEST_NULL
YDIOSMPP%IREQA = MPI_REQUEST_NULL

ALLOCATE (YLBUFF (INIO), YLBUFH (INIO))

JFLDG = 1

DO IJIO = 1, INIO

! Field data

  CALL IO_SERV_RECV_MDL (YDIOS, YDIOSMPP%ZLBUFD (:,JFLDG:JFLDG+IFLDN(IJIO)-1),&
                       & IPRIO (IJIO), KTAG, YDIOSMPP%IREQD (IJIO))

! Field descriptors if the current task has been selected for sending
  IF ((IIO_FLDSC_MIN <= IJIO) .AND. (IJIO <= IIO_FLDSC_MAX)) THEN

    ALLOCATE (YDIOSMPP%YLBUFA (IJIO)%P (IFDCS, IFLDN(IJIO)+IHDRE))

! Field descriptor
    YLBUFF (IJIO)%P => YDIOSMPP%YLBUFA (IJIO)%P (1:IFDCS,IHDRE+1:)

! Header + padding
    YLBUFH (IJIO)%P => YDIOSMPP%YLBUFA (IJIO)%P (:,1:IHDRE)

! Set general header

    YLHDR%YH2%NFLDS     = IFLDN (IJIO)
    YLHDR%YH2%IHASFLDSC = 1
    YLHDR%IPAD          = IFDCP

    YLBUFH (IJIO)%P = RESHAPE (IO_SERV_FREEZE_HDRG (YLHDR),&
           & SHAPE=(/ IFDCS, IHDRE /), PAD=(/ 0._JPRB /))

! Copy descriptors in buffers

    DO JFLDI = 1, SIZE (YLBUFF (IJIO)%P, 2)

      IF (YLHDR%YH2%IHASFLDSC > 0) THEN

        YLBUFF (IJIO)%P (:,JFLDI) = IOFLDDESC_FREEZE (YDFLDSC (JFLDG))

      ENDIF

      JFLDG = JFLDG + 1

    ENDDO

    CALL IO_SERV_SEND_MDL (YDIOS, YDIOSMPP%YLBUFA(IJIO)%P, IPRIO (IJIO), YDIOSMPP%IREQA (IJIO))

  ELSE

    JFLDG = JFLDG + IFLDN(IJIO)
  
  ENDIF

ENDDO

YDIOSMPP%INIO  = INIO    

DEALLOCATE (YLBUFF, YLBUFH)

DEALLOCATE (IFLDN)

DEALLOCATE (IPRIO)

IF (LHOOK) CALL DR_HOOK('IO_SERV_MAP_RECV_PART1',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_MAP_RECV_PART1

