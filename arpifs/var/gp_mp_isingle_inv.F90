SUBROUTINE GP_MP_ISINGLE_INV(KTS,KPROMB,KPROMBMP,KOBTYP,KOBNUM,KOBTOT,&
                       & KIT_GOM,KIT_OBS)


!**** *GP_MP_ISINGLE_INV*  Message passing of 1D integer ssm/i (OBS -> GOM)
!     1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     Purpose :  
!     -------
!     PUT INTEGER OUTPUT FROM ONEDVAR FROM GP/OBS TO OBS

!     Interface : CALL GP_MP_ISINGLE_INV(..)
!     ---------

!       Explicit arguments 
!                            KTS = Timeslot
!                            KPROMB = number of observations processed
!                            KPROMBMP = number of obs. on my processor (NOBTOT)
!                            KOBTYP(KPROMBMP) = obs types
!                            KOBNUM(KPROMBMP) = OBSHOR_CACHE(KTS)%MAPOMM
!                            KOBTOT - number of obs
!                            KIT_GOM - onedvar output in OBS space
!                            KIT_OBS - onedvar output in GP/OBS space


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
INTEGER(KIND=JPIM),INTENT(INOUT)   :: KIT_GOM(KOBTOT) 
INTEGER(KIND=JPIM),INTENT(IN)   :: KIT_OBS(KPROMB) 
INTEGER(KIND=JPIM),ALLOCATABLE :: IBUFS(:) ! Send buffer
INTEGER(KIND=JPIM),ALLOCATABLE :: IBUFR(:) ! Receive buffer
INTEGER(KIND=JPIM) :: IBP, IBUFLENR, IBUFLENS,&
 & INUM, IOBS, IOBSL, &
 & IOFF, IOFFR, IOFFS, IOFFTS, IRECV, ISEND, ISU, &
 & ITAG, ITYP, JOBS, JROC, IOBSSEND, &
 & IOBSRECV, IBUFLENP, ISS, IMAXSLEN, ILRECV(NPROC), IEND, ISTR  
             
INTEGER(KIND=JPIM), DIMENSION(NPROC) ::  ISTARTS,IENDS
INTEGER(KIND=JPIM), DIMENSION(NPROC) ::  ISTARTR,IENDR
INTEGER(KIND=JPIM), DIMENSION(NPROC-1) ::  ISENDREQ
INTEGER(KIND=JPIM) :: IGRP


REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!    -------------------------------------------------------------------
!*       1.  SETUPS.
!            ------
IF (LHOOK) CALL DR_HOOK('GP_MP_ISINGLE_INV',0,ZHOOK_HANDLE)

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

IBUFLENP = 1  ! set to max channels
      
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
ALLOCATE(IBUFS(IBUFLENS))
IBUFLENR = IBUFLENP*IOBSRECV
ALLOCATE(IBUFR(IBUFLENR))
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
          IBP=IBP+1
          IBUFS(IBP) = KIT_OBS(IOBS)
        ENDIF
      ENDIF
    ENDDO
    IF (IBP > IBUFLENS) THEN
      WRITE(NULERR,*) ' GP_MP_ISINGLE_INV:',MYPROC,ISEND,IBP,IBUFLENS
      CALL ABOR1(' GP_MP_ISINGLE_INV: SEND BUFFER TOO SMALL')
    ENDIF
  ENDIF
  IENDS(ISEND)=IBP
ENDDO

!    -------------------------------------------------------------------
!*           SEND AND RECEIVE MESSAGES
!            ------------------------
CALL MPL_BARRIER(CDSTRING='GP_MP_ISINGLE_INV:')


DO JROC=1,NPROC-1
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(NOBSSEND(ISEND,KTS) > 0) THEN
    CALL MPL_SEND(IBUFS(ISTARTS(ISEND):IENDS(ISEND)), &
     & KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC), &
     & CDSTRING='GP_MP_ISINGLE_INV:') 
  ENDIF
ENDDO

DO JROC=1,NPROC-1
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(NOBSRECV(IRECV,KTS) > 0) THEN
    ISTR=ISTARTR(IRECV)
    IEND=ISTARTR(IRECV)+NOBSRECV(IRECV,KTS)*IBUFLENP-1
    CALL MPL_RECV(IBUFR(ISTR:IEND), KSOURCE=NPRCIDS(IRECV), &
     & KMP_TYPE=JP_BLOCKING_STANDARD,KTAG=ITAG,&
     & KOUNT=ILRECV(IRECV),CDSTRING='GP_MP_ISINGLE_INV:')
  ENDIF
ENDDO


DO JROC=1,NPROC-1
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(NOBSSEND(ISEND,KTS) > 0) THEN
    CALL MPL_WAIT(IBUFS, KREQUEST=ISENDREQ(JROC), &
     & CDSTRING='GP_MP_ISINGLE_INV: WAIT FOR SEND' )  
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
      KIT_GOM(INUM) = KIT_OBS(IOBSL)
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
!            Copy model variables for SATEM/TOVS obs operators
          IBP=IBP+1
          KIT_GOM(INUM) = IBUFR(IBP)
        ENDIF
      ENDIF
    ENDDO
    IF(IBP-ISTARTR(IRECV)+1 /= ILRECV(IRECV)) THEN
      WRITE(NULERR,*)'MYPROC,IRECV,IBP,ILRECV(JROC),ISTARTR(JROC) ',&
       & MYPROC,IRECV,IBP,ILRECV(IRECV),ISTARTR(IRECV)  
!      CALL ABOR1(' GP_MP_ISINGLE_INV: IBP /= ILRECV(IRECV) ')
    ENDIF
  ENDIF

ENDDO

DEALLOCATE(IBUFS)
DEALLOCATE(IBUFR)
CALL MPL_BARRIER(CDSTRING='GP_MP_ISINGLE_INV:')

IF (LHOOK) CALL DR_HOOK('GP_MP_ISINGLE_INV',1,ZHOOK_HANDLE)

END SUBROUTINE GP_MP_ISINGLE_INV
