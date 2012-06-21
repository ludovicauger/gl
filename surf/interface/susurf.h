SUBROUTINE SUSURF(KSW,PTHRFRTI,KCSS,KSIL,KNTILES,KTSW,&
                & LD_LLCCNL,LD_LLCCNO,&
                & PRPI,PRTT,PR,PRDAY,PRLSTT,PRLMLT,PRLVTT,&
                & PRCPD,PTSTAND,PXP,PRCCNSEA,PRCCNLND,&
                & PRSUN,PRHOH2O,PRVTMP2,PRSIGMA)

!**   *SUSURF* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOESOIL*

!     Original    A.C.M. BELJAARS         E.C.M.W.F.      89/11/02


!     PURPOSE
!     -------

!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOESOIL*

!     INTERFACE.
!     ----------

!     CALL *SUSURF* FROM *SUPHEC*


!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!        *CPTAVE* IS CALLED TO GET SOIL VALUES FOR EACH OF 3 BROAD
!                                     TEXTURAL CLASSES

!     REFERENCE.
!     ----------

!     MODIFICATIONS
!     -------------
!     J.-J. MORCRETTE         E.C.M.W.F.      91/07/14
!     P. VITERBO              E.C.M.W.F.       8/10/93
!     P. Viterbo     99-03-26    Tiling of the land surface
!     C. Fischer 00-12-20 Meteo-France recode initialization of rdat to avoid
!                         memory overflow on SUN workstation
!     P. Viterbo   ECMWF   03-12-2004  Include user-defined RTHRFRTI
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB


IMPLICIT NONE

! Declaration of arguments

INTEGER(KIND=JPIM),INTENT(IN)    :: KSW 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTHRFRTI
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KCSS  
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KSIL 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KNTILES 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KTSW 
LOGICAL           ,OPTIONAL,INTENT(IN)    :: LD_LLCCNL 
LOGICAL           ,OPTIONAL,INTENT(IN)    :: LD_LLCCNO  
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRPI 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRTT 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PR 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRDAY 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRLSTT 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRLMLT 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRLVTT 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRCPD 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PTSTAND 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PXP(6,6) 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRCCNSEA 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRCCNLND 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRSUN(:) 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRHOH2O 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRVTMP2 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PRSIGMA 


!     ------------------------------------------------------------------

END SUBROUTINE SUSURF
