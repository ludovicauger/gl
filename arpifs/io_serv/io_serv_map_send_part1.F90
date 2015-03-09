SUBROUTINE IO_SERV_MAP_SEND_PART1 (YDIOS, YDFLDSC, KTAG, YDIOSMPP, KDOM_TYPE, PIOPROC1, PIOPROC2)

!**** *IO_SERV_MAP_SEND_PART1*  - Prepare field distributions on IO tasks

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 10-10-2013

!     Modifications :
!     ---------------
!      P. Marguinaud : 10-10-2013 : Distribute on a fraction of IO tasks using
!                                   PIOPROC1 and PIOPROC2
!      K. Yessad (July 2014): Move some variables.
! -------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_MAP_PLAN

USE IOFLDDESC_MOD, ONLY : IOFLDDESC,          & 
                        & NIOFLDDESC_SIZE,    &
                        & IOFLDDESC_FREEZE

USE YOMIO_SERV, ONLY : IO_SERV

USE IOMULTIBUF_MOD, ONLY : IOMULTIBUF

USE YOMIO_SERV_HDR, ONLY : NIO_SERV_HDRG_SIZE,    &
                         & NIO_SERV_HDR_IDOM_MDL, & 
                         & NIO_SERV_HDR_TYPE_FLD, &
                         & IO_SERV_FREEZE_HDRG,   &
                         & IO_SERV_HDRG

USE YOMMP0, ONLY : NPRINTLEV, MYPROC
USE YOMLUN, ONLY : NULOUT

IMPLICIT NONE

TYPE (IO_SERV),          INTENT (INOUT)           :: YDIOS           ! IO server
TYPE (IOFLDDESC),        INTENT (IN)              :: YDFLDSC (:)     ! Field descriptors
INTEGER (KIND=JPIM),     INTENT (IN)              :: KTAG            ! Tag
TYPE (IO_SERV_MAP_PLAN), INTENT (INOUT)           :: YDIOSMPP        ! Distribution plan
INTEGER (KIND=JPIM),     INTENT (IN),    OPTIONAL :: KDOM_TYPE       ! Domain type (model/fullpos)
REAL (KIND=JPRB),        INTENT (IN),    OPTIONAL :: PIOPROC1        
REAL (KIND=JPRB),        INTENT (IN),    OPTIONAL :: PIOPROC2        

#include "io_serv_alloc_buf.intfb.h"
#include "io_serv_make_chunks.intfb.h"
#include "io_serv_hdr1_init.intfb.h"
#include "io_serv_hdr2_init.intfb.h"
#include "io_serv_log.intfb.h"
#include "abor1.intfb.h"

INTEGER (KIND=JPIM)              :: IJIO           ! IO server rank index
INTEGER (KIND=JPIM)              :: INIO           ! Number of IO ranks involved

INTEGER (KIND=JPIM)              :: IHDRS (0:1)    ! Header size
INTEGER (KIND=JPIM)              :: IFDCS (0:1)    ! Field descriptor size
INTEGER (KIND=JPIM)              :: IFDCP (0:1)    ! Header padding
INTEGER (KIND=JPIM)              :: IHDRE (0:1)    ! Extra lines for header
INTEGER (KIND=JPIM)              :: IMDLP (0:1)    ! Local number of points

INTEGER (KIND=JPIM)              :: IFNUM          ! Number of fields
INTEGER (KIND=JPIM)              :: JFLDG          ! Global field counter
INTEGER (KIND=JPIM)              :: JFLDI          ! Field index on IO proc
INTEGER (KIND=JPIM)              :: IDOM_TYPE
TYPE (IOMULTIBUF),   ALLOCATABLE :: YLBUFF (:)     ! Field descriptor only
TYPE (IOMULTIBUF),   ALLOCATABLE :: YLBUFH (:)     ! Global header only
INTEGER (KIND=JPIM), POINTER     :: IFLDN  (:)     ! Number of fields per IO server rank
TYPE (IO_SERV_HDRG)              :: YLHDR 

INTEGER (KIND=JPIM), POINTER     :: IPE_FLDSC  (:) ! Processing element index
INTEGER (KIND=JPIM), POINTER     :: IIO_FLDSC  (:) ! Number of IO server ranks
INTEGER (KIND=JPIM), POINTER     :: IIO_FLDSB  (:) 
INTEGER (KIND=JPIM)              :: IIO_FLDSC_MIN  ! Min IO rank to send field descriptors
INTEGER (KIND=JPIM)              :: IIO_FLDSC_MAX  ! Max IO rank to send field descriptors
INTEGER (KIND=JPIM)              :: IIPE        
INTEGER (KIND=JPIM)              :: JS
CHARACTER(LEN=128)               :: CLMESS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_SERV_MAP_SEND_PART1',0,ZHOOK_HANDLE)

IFNUM = SIZE (YDFLDSC)
YDIOSMPP%IFNUM = IFNUM

IF (IFNUM == 0) THEN
  IF (LHOOK) CALL DR_HOOK('IO_SERV_MAP_SEND_PART1',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! Init header 1

CALL IO_SERV_HDR1_INIT (YDIOS, YLHDR%YH1)

IF (PRESENT (KDOM_TYPE)) THEN
  IDOM_TYPE = KDOM_TYPE
ELSE
  IDOM_TYPE = NIO_SERV_HDR_IDOM_MDL
ENDIF

YLHDR%YH1%IDOM   = IDOM_TYPE
YLHDR%YH1%NTYPE  = NIO_SERV_HDR_TYPE_FLD

! Init header 2

CALL IO_SERV_HDR2_INIT (YDIOS, YDFLDSC(1)%LSPEC, &
                      & YLHDR%YH1%IDOM, YLHDR%YH2)

YLHDR%YH2%IHASFLDSC = 1
YLHDR%YH2%ITAG      = KTAG
YLHDR%YH2%ISPARE    = IFNUM
  
! Plan distribution of fields on IO procs

CALL IO_SERV_MAKE_CHUNKS (KNVG_B=YDIOS%NPROC_IO, KNVG_A=IFNUM, &
                        & KVAL_B=YDIOSMPP%IPRIO, KNVL_B=IFLDN, &
                        & P1VG_B=PIOPROC1, P2VG_B=PIOPROC2)

INIO = SIZE (YDIOSMPP%IPRIO)

IF (NPRINTLEV > 0) THEN
  DO IJIO = 1, INIO
    WRITE (NULOUT, '("IO_SERV_MAP_SEND_PART1: MODEL TASK ",I6,   &
   &" WILL SEND ",I6," FIELDS TO IO TASK ",I6," WITH TAG ",&
   &I6)') MYPROC, IFLDN (IJIO), YDIOSMPP%IPRIO (IJIO), KTAG
  ENDDO
ENDIF
IF (YDIOS%LDBUG) THEN
  DO IJIO = 1, INIO
    WRITE (CLMESS, '(" MODEL TASK ",I6,   &
   &" WILL SEND ",I6," FIELDS TO IO TASK ",I6," WITH TAG ",&
   &I6)') MYPROC, IFLDN (IJIO), YDIOSMPP%IPRIO (IJIO), KTAG
    CALL IO_SERV_LOG (YDIOS, CLMESS)
  ENDDO
ENDIF

IF (YDIOS%LFLDDESC_UNIQ) THEN

! Plan distribution of field descriptors by model procs on IO server tasks :
! a single model task should send the field descriptors on IO #1,
! another single model task should send the field descriptors on IO #2,
! etc ...


  CALL IO_SERV_MAKE_CHUNKS (KNVG_B=YLHDR%YH2%NPETOT, KNVG_A=YDIOS%NPROC_IO, &
                          & KVAL_B=IPE_FLDSC, KNVL_B=IIO_FLDSC)

  ALLOCATE (IIO_FLDSB (SIZE (IPE_FLDSC)))

  IIO_FLDSB (1) = 1
  DO IIPE = 2, SIZE (IPE_FLDSC)
    IIO_FLDSB (IIPE) = IIO_FLDSC (IIPE-1) + IIO_FLDSB (IIPE-1)
  ENDDO
  DO IIPE = 2, SIZE (IPE_FLDSC)
    IIO_FLDSC (IIPE) = IIO_FLDSC (IIPE-1) + IIO_FLDSC (IIPE)
  ENDDO

! IIO_FLDSB contains now the lower bound
! IIO_FLDSC contains now the upper bound

  IIO_FLDSC_MIN = INIO+1
  IIO_FLDSC_MAX = 0

! Search min & max IO ranks to send headers to for current PE

  DO IIPE = 1, SIZE (IPE_FLDSC)
    IF (YLHDR%YH2%NPELOC == IPE_FLDSC (IIPE)) THEN
      IIO_FLDSC_MIN = MIN (IIO_FLDSC_MIN, IIO_FLDSB (IIPE))
      IIO_FLDSC_MAX = MAX (IIO_FLDSC_MAX, IIO_FLDSC (IIPE))
    ENDIF
  ENDDO

  DEALLOCATE (IPE_FLDSC, IIO_FLDSC, IIO_FLDSB)
  NULLIFY (IPE_FLDSC, IIO_FLDSC, IIO_FLDSB)

ENDIF

! Compute header & data dimensions
! JS = 0; without field descriptors
! JS = 1; with field descriptors

IFDCS (0) = 0
IFDCS (1) = NIOFLDDESC_SIZE

DO JS = 0, 1

  IMDLP (JS) = YLHDR%YH2%NSIZEL
  
  IHDRS (JS) = NIO_SERV_HDRG_SIZE
  IFDCP (JS) = MODULO (IFDCS(JS)+IMDLP(JS)-IHDRS(JS), IFDCS(JS)+IMDLP(JS))
  IHDRE (JS) = (IHDRS(JS)+IFDCP(JS))/(IFDCS(JS)+IMDLP(JS))
  
  IF ((IHDRS(JS)+IFDCP(JS)) /= (IFDCS(JS)+IMDLP(JS)) * IHDRE(JS)) &
   & CALL ABOR1 ('IO_SERV_MAP_SEND_PART1: (IHDRS+IFDCP) /= (IFDCS+IMDLP) x IHDRE')

ENDDO


! Allocate descriptors & buffers

ALLOCATE (YDIOSMPP%YLBUFA (INIO), YDIOSMPP%YLBUFD (INIO))
ALLOCATE (YLBUFF (INIO), YLBUFH (INIO))

JFLDG = 1

DO IJIO = 1, INIO

  IF (.NOT. YDIOS%LFLDDESC_UNIQ) THEN
    JS = 1
  ELSEIF ((IIO_FLDSC_MIN <= IJIO) .AND. &
    & (IJIO <= IIO_FLDSC_MAX)) THEN
    JS = 1
  ELSE
    JS = 0
  ENDIF

  CALL IO_SERV_ALLOC_BUF (YDIOS, YDIOSMPP%YLBUFA (IJIO)%P, &
                        & IFDCS(JS)+IMDLP(JS), IFLDN(IJIO)+IHDRE(JS))

! Field data
  YDIOSMPP%&
 &YLBUFD (IJIO)%P => YDIOSMPP%YLBUFA (IJIO)%P (IFDCS(JS)+1:,IHDRE(JS)+1:)

! Field descriptor
  YLBUFF (IJIO)%P => YDIOSMPP%YLBUFA (IJIO)%P (1:IFDCS(JS),IHDRE(JS)+1:)

! Header + padding
  YLBUFH (IJIO)%P => YDIOSMPP%YLBUFA (IJIO)%P (:,1:IHDRE(JS))

! Set general header

  YLHDR%YH2%NFLDS     = IFLDN (IJIO)
  YLHDR%YH2%IHASFLDSC = JS
  YLHDR%IPAD          = IFDCP(JS)

  YLBUFH (IJIO)%P = RESHAPE (IO_SERV_FREEZE_HDRG (YLHDR), &
         & SHAPE=(/ IFDCS(JS)+IMDLP(JS), IHDRE(JS) /), PAD=(/ 0._JPRB /))

! Copy descriptors in buffers

  DO JFLDI = 1, SIZE (YLBUFF (IJIO)%P, 2)

    IF (YLHDR%YH2%IHASFLDSC > 0) THEN

      YLBUFF (IJIO)%P (:,JFLDI) = IOFLDDESC_FREEZE (YDFLDSC (JFLDG))

    ENDIF

    JFLDG = JFLDG + 1

  ENDDO
  

ENDDO

!-
! A message send to the IO server will be 
! General header TYPE(IO_SERV_HDRG)
! IPAD empty words
! For each field :
! Optional descriptor TYPE(IOFLDDESC) -- NGPTOT values
!-
! The presence of the fields descriptors depends on YLHDR%YH2%IHASFLDSC
! The number of padding words can be retrieved from YLHDR%IPAD
!-

! Save data in plan object; re-used by IO_SERV_MAP_SEND_PART2

YDIOSMPP%INIO  = INIO    
IF(MYPROC == 1) THEN
  write(0,*) 'IO_SERV_MAP_SEND_PART1 ',YLHDR%YH2%ISPARE,YLHDR%YH2%ITAG,YLHDR%YH1%ISTEP,INIO,IFLDN(1)
ENDIF
DEALLOCATE (YLBUFF, YLBUFH)

DEALLOCATE (IFLDN)

IF (LHOOK) CALL DR_HOOK('IO_SERV_MAP_SEND_PART1',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_MAP_SEND_PART1
