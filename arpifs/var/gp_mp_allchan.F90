SUBROUTINE GP_MP_ALLCHAN(KTS,KPROMB,KPROMBMP,KOBTYP,KOBNUM,KOBTOT,K_SSMI_CHAN,&
                       & PZOBSV_GOM,PZOBSV_OBS)

!**** *GP_MP_ALLCHAN* Message passing of 2D ssm/i 
!     1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     Purpose :  
!     -------
!     PUT SSM/I OBS FROM OBS TO GP/OBS 

!     Interface : CALL GP_MP_ALLCHAN(..)
!     ---------

!       Explicit arguments : 
!                            KTS = Timeslot
!                            KPROMB = number of observations processed 
!                            KPROMBMP = number of obs. on my processor (NOBTOT)
!                            KOBTYP(KPROMBMP) = obs types
!                            KOBNUM(KPROMBMP) = OBSHOR_CACHE(KTS)%MAPOMM
!                            KOBTOT - number of obs
!                            K_SSMI_CHAN - number of ssmi channels
!                            PZOBSV_GOM - ssmi obs in OBS space
!                            PZOBSV_OBS - ssmi obs in GP/OBS space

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
REAL(KIND=JPRB)   ,INTENT(IN)   :: PZOBSV_GOM(K_SSMI_CHAN,KOBTOT) 
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PZOBSV_OBS(K_SSMI_CHAN,KPROMB) 

REAL(KIND=JPRB),ALLOCATABLE :: ZBUFS(:) ! Send buffer
REAL(KIND=JPRB),ALLOCATABLE :: ZBUFR(:) ! Receive buffer
INTEGER(KIND=JPIM) :: IBP, IBUFLENR, IBUFLENS,&
 & INUM, IOBS, IOBSL, &
 & IOFF, IOFFR, IOFFS, IOFFTS, IRECV, ISEND, ISU, &
 & ITAG, ITYP, J, JOBS, JROC, IOBSSEND, &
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

IF (LHOOK) CALL DR_HOOK('GP_MP_ALLCHAN',0,ZHOOK_HANDLE)

ISTARTS (:) = 0
ISTARTR (:) = 0
IENDS   (:) = 0
IENDR   (:) = 0
ISU         = 0

!    -------------------------------------------------------------------
!*       2.  EXCHANGE OBS.EQ. WITH OTHER PROCESSORS.
!            --------------------------------------

IOBSSEND = SUM(NOBSSEND(:,KTS))-NOBSSEND(MYPROC,KTS)
IOBSRECV = SUM(NOBSRECV(:,KTS))-NOBSRECV(MYPROC,KTS)

IENDS (:) = 0

ITAG = MTAGOBSEQ

IBUFLENP = K_SSMI_CHAN  ! set to max channels
      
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
          DO J=1,K_SSMI_CHAN
            IBP=IBP+1
            ZBUFR(IBP) = PZOBSV_GOM(J,INUM)
          ENDDO
        ENDIF
      ENDIF
    ENDDO

    IF (IBP > IBUFLENR) THEN
      WRITE(NULERR,*) ' GP_MP_ALLCHAN:',MYPROC,IRECV,IBP,IBUFLENR
      CALL ABOR1(' GP_MP_ALLCHAN: SEND BUFFER TOO SMALL')
    ENDIF

  ENDIF
  IENDR(IRECV)=IBP
ENDDO

!    -------------------------------------------------------------------
!*           SEND AND RECEIVE MESSAGES
!            ------------------------
CALL MPL_BARRIER(CDSTRING='GP_MP_ALLCHAN:')

DO JROC=1,NPROC-1
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(NOBSRECV(IRECV,KTS) > 0) THEN
    CALL MPL_SEND(ZBUFR(ISTARTR(IRECV):IENDR(IRECV)), &
     & KDEST=NPRCIDS(IRECV),KTAG=ITAG, &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC), &
     & CDSTRING='GP_MP_ALLCHAN:')  
  ENDIF
ENDDO

DO JROC=1,NPROC-1
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(NOBSSEND(ISEND,KTS) > 0) THEN
    ISTR=ISTARTS(ISEND)
    IEND=ISTARTS(ISEND)+NOBSSEND(ISEND,KTS)*IBUFLENP-1
    CALL MPL_RECV(ZBUFS(ISTR:IEND), KSOURCE=NPRCIDS(ISEND), &
     & KMP_TYPE=JP_BLOCKING_STANDARD,KTAG=ITAG,&
     & KOUNT=ILRECV(ISEND),CDSTRING='GP_MP_ALLCHAN:')  
  ENDIF
ENDDO

DO JROC=1,NPROC-1
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(NOBSRECV(IRECV,KTS) > 0) THEN
    CALL MPL_WAIT(ZBUFR, KREQUEST=ISENDREQ(JROC), &
     & CDSTRING='GP_MP_ALLCHAN: WAIT FOR SEND' )  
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
      DO J=1,K_SSMI_CHAN
        PZOBSV_OBS(J,IOBSL) = PZOBSV_GOM(J,INUM)
      ENDDO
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
          DO J=1,K_SSMI_CHAN
            IBP=IBP+1
            PZOBSV_OBS(J,IOBS) = ZBUFS(IBP)
          ENDDO
        ENDIF
      ENDIF
    ENDDO
    IF(IBP-ISTARTS(ISEND)+1 /= ILRECV(ISEND)) THEN
      WRITE(NULERR,*)'MYPROC,ISEND,IBP,ILRECV(JROC),ISTARTS(JROC) ',&
       & MYPROC,ISEND,IBP,ILRECV(ISEND),ISTARTS(ISEND)  
!      CALL ABOR1(' GP_MP_ALLCHAN: IBP /= ILRECV(ISEND) ')
    ENDIF
  ENDIF
ENDDO

DEALLOCATE(ZBUFS)
DEALLOCATE(ZBUFR)
CALL MPL_BARRIER(CDSTRING='GP_MP_ALLCHAN:')

IF (LHOOK) CALL DR_HOOK('GP_MP_ALLCHAN',1,ZHOOK_HANDLE)
END SUBROUTINE GP_MP_ALLCHAN
