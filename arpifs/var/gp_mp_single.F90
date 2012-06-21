SUBROUTINE GP_MP_SINGLE(KTS,KPROMB,KPROMBMP,KOBTYP,KOBNUM,KOBTOT,&
                       & PZEANG_GOM,PZEANG_OBS)

!**** *GP_MP_SINGLE* Message passing of 1D ssm/i
!     1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     Purpose :  
!     -------
!     PUT ZENITH ANGLE FROM OBS TO GP/OBS

!     Interface : CALL GP_MP_SINGLE(..)
!     ---------

!       Explicit arguments 
!                            KTS = Timeslot
!                            KPROMB = number of observations processed
!                            KPROMBMP = number of obs. on my processor (NOBTOT)
!                            KOBTYP(KPROMBMP) = obs types
!                            KOBNUM(KPROMBMP) = OBSHOR_CACHE(KTS)%MAPOMM
!                            KOBTOT - number of obs
!                            PZEANG_GOM - zenith angle in OBS space
!                            PZEANG_OBS - zenith angle in GP/OBS space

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
REAL(KIND=JPRB)   ,INTENT(IN)   :: PZEANG_GOM(KOBTOT) 
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PZEANG_OBS(KPROMB) 
REAL(KIND=JPRB),ALLOCATABLE :: ZBUFS(:) ! Send buffer
REAL(KIND=JPRB),ALLOCATABLE :: ZBUFR(:) ! Receive buffer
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
IF (LHOOK) CALL DR_HOOK('GP_MP_SINGLE',0,ZHOOK_HANDLE)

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
ALLOCATE(ZBUFS(IBUFLENS))
IBUFLENR = IBUFLENP*IOBSRECV
ALLOCATE(ZBUFR(IBUFLENR))
IMAXSLEN = NCOMBFLEN/MAX(NPROC-1,1)

!    -------------------------------------------------------------------
!*       2.  SEND OBS.EQ. TO  OTHER PROCESSORS.
!            ----------------------------------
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
          ZBUFR(IBP) = PZEANG_GOM(INUM) 
        ENDIF
      ENDIF
    ENDDO

    IF (IBP > IBUFLENR) THEN
      WRITE(NULERR,*) ' MPOBSEQ:',MYPROC,IRECV,IBP,IBUFLENR
      CALL ABOR1(' MPOBSEQ: SEND BUFFER TOO SMALL')
    ENDIF

  ENDIF
  IENDR(IRECV)=IBP

ENDDO

!    -------------------------------------------------------------------
!*           SEND AND RECEIVE MESSAGES
!            ------------------------
CALL MPL_BARRIER(CDSTRING='GP_MP_SINGLE:')

DO JROC=1,NPROC-1
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(NOBSRECV(IRECV,KTS) > 0) THEN
    CALL MPL_SEND(ZBUFR(ISTARTR(IRECV):IENDR(IRECV)), &
     & KDEST=NPRCIDS(IRECV),KTAG=ITAG, &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC), &
     & CDSTRING='GP_MP_SINGLE:')  
  ENDIF
ENDDO

DO JROC=1,NPROC-1
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(NOBSSEND(ISEND,KTS) > 0) THEN
    ISTR=ISTARTS(ISEND)
    IEND=ISTARTS(ISEND)+NOBSSEND(ISEND,KTS)*IBUFLENP-1
    CALL MPL_RECV(ZBUFS(ISTR:IEND), KSOURCE=NPRCIDS(ISEND), &
     & KMP_TYPE=JP_BLOCKING_STANDARD,KTAG=ITAG,&
     & KOUNT=ILRECV(ISEND),CDSTRING='GP_MP_SINGLE:')  
  ENDIF
ENDDO

DO JROC=1,NPROC-1
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(NOBSRECV(IRECV,KTS) > 0) THEN
    CALL MPL_WAIT(ZBUFR, KREQUEST=ISENDREQ(JROC), &
     & CDSTRING='GP_MP_SINGLE: WAIT FOR SEND' )  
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
      PZEANG_OBS(IOBSL) = PZEANG_GOM(INUM) 
    ENDIF
  ENDIF
ENDDO

!    ------------------------------------------------------------------
!*             UNPACK RECEIVE BUFFER
!              -----------------------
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
          PZEANG_OBS(IOBS) = ZBUFS(IBP)
        ENDIF
      ENDIF
    ENDDO
    IF(IBP-ISTARTS(ISEND)+1 /= ILRECV(ISEND)) THEN
      WRITE(NULERR,*)'MYPROC,ISEND,IBP,ILRECV(JROC),ISTARTS(JROC) ',&
       & MYPROC,ISEND,IBP,ILRECV(ISEND),ISTARTS(ISEND)  
!      CALL ABOR1(' GP_MP_SINGLE: IBP /= ILRECV(ISEND) ')
    ENDIF
  ENDIF
ENDDO

DEALLOCATE(ZBUFS)
DEALLOCATE(ZBUFR)
CALL MPL_BARRIER(CDSTRING='GP_MP_SINGLE:')

IF (LHOOK) CALL DR_HOOK('GP_MP_SINGLE',1,ZHOOK_HANDLE)

END SUBROUTINE GP_MP_SINGLE
