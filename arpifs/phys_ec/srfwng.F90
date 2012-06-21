SUBROUTINE SRFWNG(&
 & KIDIA,KFDIA,KLON,KLEVS,&
 & KDHVWLS,KDHFWLS,&
 & PTMST,&
 & PWL,PWLMX,PWSA,&
 & PROS,PROD,PWFSD,&
 & LDLAND,&
 & PDHWLS)  

!**** *SRFWNG* -  COMPUTES CORRECTIONS TO AVOID NEGATIVE SOIL MOISTURE.

!     Original    P.VITERBO      E.C.M.W.F.     16/01/89
!     Modified    P.VITERBO    99-03-26     Tiling of the land surface

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES CORRECTIONS IN THE SOIL MOISTURE OF
!     THE SKIN, SURFACE AND DEEP RESERVOIR AND RUN-OFF TO AVOID NEGATIVE
!     SOIL MOISTURE VALUES.

!**   INTERFACE.
!     ----------

!          *SRFWNG* IS CALLED FROM *SURF*.

!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SOIL LAYERS
!    *KDHVWLS*    Number of variables for soil water budget
!    *KDHFWLS*    Number of fluxes for soil water budget

!     INPUT PARAMETERS (REAL):

!    *PTMST*     TIME STEP FOR THE PHYSICS                       S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 (ACCUMULATED,REAL):

!     INPUT/OUTPUT PARAMETERS AT T+1 (UNFILTERED,REAL):

!    *PWL*        SKIN RESERVOIR WATER CONTENT                   M
!    *PWLMX*      MAXIMUM SKIN RESERVOIR CONTENT                 M
!    *PWSA*       SOIL MOISTURE                                SCALED M

!     INPUT/OUTPUT PARAMETERS (REAL):

!    *PROS*       RUN-OFF FOR THE SURFACE LAYER                  M
!    *PROD*       RUN-OFF FOR DEEPER LAYERS (EXCEPT DRAINAGE)    M
!    *PWFSD*      WATER FLUX BETWEEN SURFACE AND DEEP LAYER     M/S

!     OUTPUT PARAMETERS (DIAGNOSTIC):
!    *PDHWLS*     Diagnostic array for soil water (see module yomcdh)

!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RWSAT    ,RDAW

!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDHVWLS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDHFWLS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMST 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWL(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWLMX(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWSA(KLON,KLEVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PROS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROD(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWFSD(KLON) 
LOGICAL           ,INTENT(IN)    :: LDLAND(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDHWLS(KLON,KLEVS,KDHVWLS+KDHFWLS) 
!*         0.2    DECLARATION OF LOCAL VARIABLES.
!                 ----------- -- ----- ----------

REAL(KIND=JPRB) :: ZDWS(KLON)

INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRB) :: ZD1, ZD2, ZD3, ZD4, ZDWC1, ZDWC2, ZDWD, ZDZWL,&
 & ZROG, ZRRR2, ZRRR3, ZRRR4, ZWSAT  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------

!*               PHYSICAL CONSTANTS.
!                -------- ----------

IF (LHOOK) CALL DR_HOOK('SRFWNG',0,ZHOOK_HANDLE)
ZD1=RDAW(1)
ZD2=RDAW(2)
ZD3=RDAW(3)
ZD4=RDAW(4)
ZWSAT=RWSAT

!     ------------------------------------------------------------------

!*         2. WATER CORRECTIONS AND VEGETATION RATIO UPDATE.
!             ----- ----------- --- ---------- ----- -------

DO JL=KIDIA,KFDIA

  IF (LDLAND(JL)) THEN

!          LIMIT PWL        PWL < ZWLMX
    ZDZWL=MAX(0.0_JPRB,PWL(JL)-PWLMX(JL))
    PWL(JL)=PWL(JL)-ZDZWL
    PWSA(JL,1)=PWSA(JL,1)+ZDZWL

!          LIMIT PW1       0. < PWS < WSAT

    ZDWS(JL)=MIN(PWSA(JL,1),0.0_JPRB)
    PWSA(JL,1)=PWSA(JL,1)-ZDWS(JL)
    PWSA(JL,2)=PWSA(JL,2)+ZDWS(JL)*ZD1/ZD2
    ZROG=MAX(0.0_JPRB,PWSA(JL,1)-ZWSAT)
    PROS(JL)=PROS(JL)+ZROG
    PWSA(JL,1)=PWSA(JL,1)-ZROG
    PWFSD(JL)=PWFSD(JL)+ZDWS(JL)/PTMST

! DDH diagnostics (runoff)
!    (negative values mean water lost by the layer)
    PDHWLS(JL,1,6)=PDHWLS(JL,1,6)-(RHOH2O/PTMST)*(ZDWS(JL)+ZROG)
    PDHWLS(JL,2,6)=PDHWLS(JL,2,6)+(RHOH2O/PTMST)*ZDWS(JL)

!          LIMIT PW2       0. < PWD < WSAT

    ZDWD=MIN(PWSA(JL,2),0.0_JPRB)
    PWSA(JL,2)=PWSA(JL,2)-ZDWD
    PWSA(JL,3)=PWSA(JL,3)+ZDWD*(ZD2/ZD1)*ZD1/ZD3
    ZRRR2=MAX(0.0_JPRB,PWSA(JL,2)-ZWSAT)
    PROD(JL)=ZD2/ZD1*ZRRR2
    PWSA(JL,2)=PWSA(JL,2)-ZRRR2
! DDH diagnostics (runoff)
!    (negative values mean water lost by the layer)
    PDHWLS(JL,2,6)=PDHWLS(JL,2,6)-(RHOH2O/PTMST)*(ZD2/ZD1)*(ZDWD+ZRRR2)
    PDHWLS(JL,3,6)=PDHWLS(JL,3,6)+(RHOH2O/PTMST)*(ZD2/ZD1)*(ZDWD)

!          LIMIT PW3      0. < PWC1 < WSAT

    ZDWC1=MIN(PWSA(JL,3),0.0_JPRB)
    PWSA(JL,3)=PWSA(JL,3)-ZDWC1
    PWSA(JL,4)=PWSA(JL,4)+ZDWC1*(ZD3/ZD1)*ZD1/ZD4
    ZRRR3=MAX(0.0_JPRB,PWSA(JL,3)-ZWSAT)
    PWSA(JL,3)=PWSA(JL,3)-ZRRR3
    PROD(JL)=PROD(JL)+ZD3/ZD1*ZRRR3
! DDH diagnostics (runoff)
!    (negative values mean water lost by the layer)
    PDHWLS(JL,3,6)=PDHWLS(JL,3,6)-(RHOH2O/PTMST)*(ZD3/ZD1)*(ZDWC1+ZRRR3)
    PDHWLS(JL,4,6)=PDHWLS(JL,4,6)+(RHOH2O/PTMST)*(ZD3/ZD1)*(ZDWC1)

!          LIMIT PW4      0. < PWC2 < WSAT

    ZDWC2=MIN(PWSA(JL,4),0.0_JPRB)
    PWSA(JL,4)=PWSA(JL,4)-ZDWC2
    ZRRR4=MAX(0.0_JPRB,PWSA(JL,4)-ZWSAT)
    PWSA(JL,4)=PWSA(JL,4)-ZRRR4
    PROD(JL)=PROD(JL)+ZD4/ZD1*ZRRR4
! DDH diagnostics (runoff)
!    (negative values mean water lost by the layer)
    PDHWLS(JL,4,6)=PDHWLS(JL,4,6)-(RHOH2O/PTMST)*(ZD4/ZD1)*(ZDWC2+ZRRR4)
  ELSE

!          SEA POINTS

    PROD(JL)=0.0_JPRB
    ZDWS(JL)=0.0_JPRB
    PWFSD(JL)=0.0_JPRB

  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK('SRFWNG',1,ZHOOK_HANDLE)
END SUBROUTINE SRFWNG
