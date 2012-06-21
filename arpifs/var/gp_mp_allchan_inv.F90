SUBROUTINE GP_MP_ALLCHAN_INV(KTS,KPROMB,KPROMBMP,KOBTYP,KOBNUM,KOBTOT, &
                       & K_SSMI_CHAN,KFLDS,&
                       & PZOBSV_GOM,PZOBSV_OBS,KID_GOM,KID_OBS)

!**** *GP_MP_ALLCHAN_INV* Message passing of 2D ssm/i (OBS -> GOM)
!     1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     Purpose :  
!     -------
!     PUT OUTPUT FROM ONEDVAR FROM GP/OBS TO OBS


!     Interface : CALL GP_MP_ALLCHAN_INV(..)
!     ---------

!       Explicit arguments : 
!                            KTS = Timeslot
!                            KPROMB = number of observations processed
!                            KPROMBMP = number of obs. on my processor (NOBTOT)
!                            KOBTYP(KPROMBMP) = obs types
!                            KOBNUM(KPROMBMP) = OBSHOR_CACHE(KTS)%MAPOMM
!                            KOBTOT - number of obs
!                            K_SSMI_CHAN - number of ssmi channels
!                            KFLDS - number of fields
!                            PZOBSV_GOM - onedvar output in OBS space
!                            PZOBSV_OBS - onedvar output in GP/OBS space

!       Implicit arguments : 
!       ------------------

!     Externals :   MPL_RECV - receive message
!     ---------     MPL_SEND - send message

!     Author : Deborah Salmond
!     DATE  : 02-04-2004
!     ------

!     Modifications :
!     M.Hamrud    : 15-Mar-2005 New GOM structures
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMTVRAD , ONLY :  SATGRP_TABLE
USE YOMCT0   , ONLY : NPROC    
USE YOMLUN   , ONLY : NULERR   
USE YOMCOCTP , ONLY :       NSATEM   
USE YOMGLOBS , ONLY : NOBSSEND ,NSTASEND ,&
 & NTYPSEND ,NOBSRECV ,NSTARECV ,NLOCRECV  
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC    ,NCOMBFLEN
USE YOMTAG   , ONLY : MTAGOBSEQ
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KTS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMBMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBTYP(KPROMBMP) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBNUM(KPROMBMP) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBTOT
INTEGER(KIND=JPIM),INTENT(IN)    :: K_SSMI_CHAN
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDS
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PZOBSV_GOM(K_SSMI_CHAN,KOBTOT,KFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)   :: PZOBSV_OBS(K_SSMI_CHAN,KPROMB,KFLDS) 
INTEGER(KIND=JPIM),INTENT(IN)   :: KID_GOM(KOBTOT) 
INTEGER(KIND=JPIM),INTENT(IN)   :: KID_OBS(KPROMB) 

REAL(KIND=JPRB),ALLOCATABLE :: ZBUFS(:) ! Send buffer
REAL(KIND=JPRB),ALLOCATABLE :: ZBUFR(:) ! Receive buffer
INTEGER(KIND=JPIM) :: IBP, IBUFLENR, IBUFLENS,&
 & INUM, IOBS, IOBSL, &
 & IOFF, IOFFR, IOFFS, IOFFTS, IRECV, ISEND, ISU, &
 & ITAG, ITYP, J, JOBS, JROC, IOBSSEND, &
 & IOBSRECV, IBUFLENP, ISS, IMAXSLEN, ILRECV(NPROC), IEND, ISTR, IFLD
             
INTEGER(KIND=JPIM), DIMENSION(NPROC) ::  ISTARTS,IENDS
INTEGER(KIND=JPIM), DIMENSION(NPROC) ::  ISTARTR,IENDR
INTEGER(KIND=JPIM), DIMENSION(NPROC-1) ::  ISENDREQ
INTEGER(KIND=JPIM) :: IGRP


REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!    -------------------------------------------------------------------
!*       1.  SETUPS.
!            ------

IF (LHOOK) CALL DR_HOOK('GP_MP_ALLCHAN_INV',0,ZHOOK_HANDLE)

ISTARTS(:)=0
ISTARTR(:)=0
IENDS(:)=0
IENDR(:)=0

ISU  =0

!    -------------------------------------------------------------------
!*       2.  EXCHANGE OBS.EQ. WITH OTHER PROCESSORS.
!            --------------------------------------

IOBSSEND = SUM(NOBSSEND(:,KTS))-NOBSSEND(MYPROC,KTS)
IOBSRECV = SUM(NOBSRECV(:,KTS))-NOBSRECV(MYPROC,KTS)

IENDS(:) = 0

ITAG  = MTAGOBSEQ

IBUFLENP = KFLDS*K_SSMI_CHAN  ! set to max channels
      
ISS = 1
DO JROC=1,NPROC
  IF(JROC /= MYPROC) THEN
    ISTARTR(JROC) = ISS
    ISS = ISS+NOBSRECV(JROC,KTS)*IBUFLENP
  ENDIF
ENDDO
IENDR(:) = ISTARTR(:)

ISS = 1
DO JROC=1,NPROC
  IF(JROC /= MYPROC) THEN
    ISTARTS(JROC) = ISS
    ISS = ISS+NOBSSEND(JROC,KTS)*IBUFLENP
  ENDIF
ENDDO

IBUFLENS = IBUFLENP*IOBSSEND
ALLOCATE(ZBUFS(IBUFLENS))
IBUFLENR = IBUFLENP*IOBSRECV
ALLOCATE(ZBUFR(IBUFLENR))
IMAXSLEN = NCOMBFLEN/MAX(NPROC-1,1)

!    -------------------------------------------------------------------
!*       2.  SEND OBS.EQ. TO  OTHER PROCESSORS.
!            ----------------------------------
DO JROC=1,NPROC-1

!*        2.1  SEND

  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(NOBSSEND(ISEND,KTS) > 0) THEN
    IBP=ISTARTS(ISEND)-1

!*        2.1.1 PACK SEND BUFFER

    IOFF = NSTASEND(ISEND,KTS)                   ! Offset within send ar.
    IOFFTS = NSTASEND(ISEND,KTS)-NSTASEND(1,KTS) ! Offset within timeslot
    DO JOBS = 1,NOBSSEND(ISEND,KTS)
      IOBS = IOFFTS+JOBS
      ITYP = MOD(NTYPSEND(IOFF+JOBS),100)
      IF (ITYP == NSATEM) THEN
        IGRP = MOD(NTYPSEND(IOFF+JOBS)/100,100)
        IF(SATGRP_TABLE(IGRP)%sensor == 6 )THEN
!            Copy model variables for SATEM/TOVS obs operators
          IF(KID_OBS(IOBS)/=-1)THEN
            DO IFLD=1,KFLDS
              DO J=1,K_SSMI_CHAN
                IBP=IBP+1
                ZBUFS(IBP) = PZOBSV_OBS(J,IOBS,IFLD)
              ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO
    IF (IBP > IBUFLENS) THEN
      WRITE(NULERR,*) ' GP_MP_ALLCHAN_INV:',MYPROC,ISEND,IBP,IBUFLENS
      CALL ABOR1(' GP_MP_ALLCHAN_INV: SEND BUFFER TOO SMALL')
    ENDIF
  ENDIF
  IENDS(ISEND)=IBP
ENDDO


!    -------------------------------------------------------------------
!*           SEND AND RECEIVE MESSAGES
!            ------------------------
CALL MPL_BARRIER(CDSTRING='GP_MP_ALLCHAN_INV:')

DO JROC=1,NPROC-1
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(NOBSSEND(ISEND,KTS) > 0) THEN
    CALL MPL_SEND(ZBUFS(ISTARTS(ISEND):IENDS(ISEND)), &
     & KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC), &
     & CDSTRING='GP_MP_ALLCHAN_INV:')
  ENDIF
ENDDO

DO JROC=1,NPROC-1
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(NOBSRECV(IRECV,KTS) > 0) THEN
    ISTR=ISTARTR(IRECV)
    IEND=ISTARTR(IRECV)+NOBSRECV(IRECV,KTS)*IBUFLENP-1
    CALL MPL_RECV(ZBUFR(ISTR:IEND), KSOURCE=NPRCIDS(IRECV), &
     & KMP_TYPE=JP_BLOCKING_STANDARD,KTAG=ITAG,&
     & KOUNT=ILRECV(IRECV),CDSTRING='GP_MP_ALLCHAN_INV:')
  ENDIF
ENDDO

DO JROC=1,NPROC-1
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(NOBSSEND(ISEND,KTS) > 0) THEN
    CALL MPL_WAIT(ZBUFS, KREQUEST=ISENDREQ(JROC), &
     & CDSTRING='GP_MP_ALLCHAN_INV: WAIT FOR SEND' )  
  ENDIF
ENDDO

!    ------------------------------------------------------------------
!*       2.  COPY YOUR OWN OBS.EQ. TO RECEIVE ARRAYS
!            ---------------------------------------

IOFFS = NSTASEND(MYPROC,KTS)-NSTASEND(1,KTS) ! Offset within timeslot
IOFFR = NSTARECV(MYPROC,KTS)                 ! Global offset
DO JOBS = 1,NOBSSEND(MYPROC,KTS)
  IOBSL = IOFFS+JOBS             ! where obs comes from
  IOBS  = NLOCRECV(IOFFR+JOBS)   ! where obs goes to
  INUM = KOBNUM(IOBS)
  ITYP = MOD(KOBTYP(IOBS),100)
  IF (ITYP == NSATEM) THEN
    IGRP = MOD(KOBTYP(IOBS)/100,100)
    IF(SATGRP_TABLE(IGRP)%sensor == 6 )THEN
      IF(KID_OBS(IOBSL)/=-1)THEN
        DO IFLD=1,KFLDS
          DO J=1,K_SSMI_CHAN
           PZOBSV_GOM(J,INUM,IFLD) = PZOBSV_OBS(J,IOBSL,IFLD)
          ENDDO
        ENDDO
      ENDIF
    ENDIF
  ENDIF
ENDDO

!    ------------------------------------------------------------------
!*             UNPACK RECEIVE BUFFER
!              -----------------------
DO JROC=1,NPROC-1
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(NOBSRECV(IRECV,KTS) > 0) THEN
    IBP = ISTARTR(IRECV)-1
    IOFF = NSTARECV(IRECV,KTS)
    DO JOBS = 1,NOBSRECV(IRECV,KTS)
      IOBS = NLOCRECV(IOFF+JOBS)
      INUM = KOBNUM(IOBS)
      ITYP = MOD(KOBTYP(IOBS),100)
      IF (ITYP == NSATEM) THEN
        IGRP = MOD(KOBTYP(IOBS)/100,100)
        IF(SATGRP_TABLE(IGRP)%sensor == 6 )THEN
          IF(KID_GOM(INUM)/=-1)THEN
            DO IFLD=1,KFLDS
              DO J=1,K_SSMI_CHAN
                IBP=IBP+1
                PZOBSV_GOM(J,INUM,IFLD) = ZBUFR(IBP)
              ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    IF(IBP-ISTARTR(IRECV)+1 /= ILRECV(IRECV)) THEN
      WRITE(NULERR,*)'MYPROC,IRECV,IBP,ILRECV(JROC),ISTARTR(JROC) ',&
       & MYPROC,IRECV,IBP,ILRECV(IRECV),ISTARTR(IRECV)  
!      CALL ABOR1(' GP_MP_ALLCHAN_INV: IBP /= ILRECV(IRECV) ')
    ENDIF

  ENDIF
ENDDO

DEALLOCATE(ZBUFS)
DEALLOCATE(ZBUFR)
CALL MPL_BARRIER(CDSTRING='GP_MP_ALLCHAN_INV:')

IF (LHOOK) CALL DR_HOOK('GP_MP_ALLCHAN_INV',1,ZHOOK_HANDLE)
END SUBROUTINE GP_MP_ALLCHAN_INV
