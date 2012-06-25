#ifdef RS6K
@PROCESS HOT  
#endif
SUBROUTINE LWVDR &
 & ( KIDIA,  KFDIA, KLON , KLEV  , KTRAER,&
 & PABCU,  PDBDT,&
 & PGA  ,  PGB,&
 & PCNTRB, PDISD, PDISU, PDWFSU, &
! for adjoint computation
 & PCOND  , PTTPA  , PTTPB , PTTA , PTTB  ,&
 & PZZA   , PZZB   , PXNA  , PXNB , PXDIVA,&
 & PXDIVB , PZZA1  , PZZB1 , PXNA1, PXNB1 ,&
 & PXDIVA1, PXDIVB1, PTTPA1, PTTPB1 &
 & )  

!**** *LWVDR*   - L.W., VERTICAL INTEGRATION, DISTANT LAYERS

!     PURPOSE.
!     --------
!           CARRIES OUT THE VERTICAL INTEGRATION ON THE DISTANT LAYERS

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! PABCU  : (KLON,NUA,3*KLEV+1) ; ABSORBER AMOUNTS
! PDBDT  : (KLON,KLEV)         ; LAYER PLANCK FUNCTION GRADIENT
! PGA, PGB                     ; PADE APPROXIMANTS
!     ==== OUTPUTS ===
! PCNTRB : (KLON,KLEV+1,KLEV+1); ENERGY EXCHANGE MATRIX
! PDIS.. : (KLON,KLEV+1)       ; CONTRIBUTION BY DISTANT LAYERS
! PDWFSU : (KLON,NSIL)         ; SPECTRAL DOWNWARD FLUX AT SURFACE

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. PERFORMS THE VERTICAL INTEGRATION CORRESPONDING TO THE
!     CONTRIBUTIONS OF THE DISTANT LAYERS USING TRAPEZOIDAL RULE

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-07-14
!------
!        M. Janiskova  16-Jan-2006 reduced routine based on lwvd 
!xxxxx
!        M.Janiskova   23-Nov-2006 reduced version for H2O and CO2
!                                  based on lwvd
!        M.Janiskova   23-Jan-2008 condition PCOND for reduced loops
!        J.Hague       08-Feb-2008 code optimization
!        M.Janiskova   20-May-2008 using shorter NPROMALW instead  
!                                  of KLON
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOELW    , ONLY : NSIL     ,NIPD     ,NUA      ,NG1P1
USE YOELWRAD , ONLY : NPROMALW

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTRAER 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PABCU(KLON,NUA,3*KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBDT(KLON,NSIL,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGA(KLON,NIPD,2,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGB(KLON,NIPD,2,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCNTRB(KLON,KLEV+1,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDISD(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDISU(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDWFSU(KLON,NSIL) 
! for adjoint computation
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOND(NPROMALW,KLEV+1,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTTPA(NPROMALW,KLEV+1,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTTPB(NPROMALW,KLEV+1,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTTA(NPROMALW,KTRAER*KLEV,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTTB(NPROMALW,KTRAER*KLEV,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZA(NPROMALW,KTRAER*KLEV,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZB(NPROMALW,KTRAER*KLEV,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXNA(NPROMALW,KTRAER*KLEV,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXNB(NPROMALW,KTRAER*KLEV,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXDIVA(NPROMALW,KTRAER*KLEV,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXDIVB(NPROMALW,KTRAER*KLEV,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZA1(NPROMALW,KTRAER,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZB1(NPROMALW,KTRAER,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXNA1(NPROMALW,KTRAER,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXNB1(NPROMALW,KTRAER,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXDIVA1(NPROMALW,KTRAER,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXDIVB1(NPROMALW,KTRAER,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTTPA1(KLON,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTTPB1(KLON,KLEV+1)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

!-----------------------------------------------------------------------

!              ------------

INTEGER(KIND=JPIM) :: IJKL, IKD1, IKD2, IKJ, IKJP1, IKM1, IKN,&
 & IKP1, IKU1, IKU2, JA, JK, JKJ, JL, JLK, IJA, IKJ1
INTEGER(KIND=JPIM) :: I1,I2,I3,I4,I5,I6,I7,I8,I9
INTEGER(KIND=JPIM) :: IJA1
LOGICAL :: LL_DO(KLON)
INTEGER(KIND=JPIM) :: IC, ILOOP, IJL

REAL(KIND=JPRB) :: ZTTP(KIDIA:KFDIA,KTRAER,KLEV+1)
REAL(KIND=JPRB) :: ZWW1, ZWW2, ZWW3, ZWW4, ZWW5, ZWW6
REAL(KIND=JPRB) :: ZWD1, ZWD2, ZWD3, ZWD4, ZWD5, ZWD6
REAL(KIND=JPRB) :: ZXD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!#include "lwttm.intfb.h"

!-----------------------------------------------------------------------

!*         1.    INITIALIZATION
!                --------------

!*         1.1     INITIALIZE LAYER CONTRIBUTIONS
!                  ------------------------------

IF (LHOOK) CALL DR_HOOK('LWVDR',0,ZHOOK_HANDLE)

!ILOOP = (KFDIA/(KFDIA-KIDIA+1)-1)*NPROMALW
ILOOP = KIDIA-1

DO JK = 1, KLEV+1
  DO JL = KIDIA,KFDIA
    PDISD(JL,JK) = 0.0_JPRB
    PDISU(JL,JK) = 0.0_JPRB
  ENDDO
ENDDO

!*         1.2     INITIALIZE TRANSMISSION FUNCTIONS
!                  ---------------------------------

DO JK = 1, KLEV+1
  DO JA = 1, KTRAER
    DO JL = KIDIA,KFDIA
      IJL = JL - ILOOP

      ZTTP(JL,JA,JK) = 1.0_JPRB
!for adjoint computation
      PTTA(IJL,JA,JK) = 1.0_JPRB
      PTTB(IJL,JA,JK) = 1.0_JPRB
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         2.      VERTICAL INTEGRATION
!                  --------------------

!*         2.2     CONTRIBUTION FROM DISTANT LAYERS
!                  ---------------------------------

!*         2.2.1   DISTANT AND ABOVE LAYERS
!                  ------------------------

!*         2.2.2   FIRST UPPER LEVEL
!                  -----------------

DO JK = KLEV-1,1,-1
  IKP1=JK+1
  IKN=(JK-1)*NG1P1+1
  IKD1= JK  *NG1P1+1

  DO JA = 1 , 8
    DO JL = KIDIA,KFDIA
      IJL = JL - ILOOP

      PZZA1(IJL,JA,JK) = SQRT(PABCU(JL,JA,IKN)-PABCU(JL,JA,IKD1)+1.d-25)
      ZXD = PGB( JL,JA,1,JK) &
       & + PZZA1(IJL,JA,JK)* (PGB( JL,JA,2,JK) + PZZA1(IJL,JA,JK) )
      PXNA1(IJL,JA,JK) = PGA( JL,JA,1,JK) &
       & + PZZA1(IJL,JA,JK)*PGA( JL,JA,2,JK)
      PXDIVA1(IJL,JA,JK) = 1.0_JPRB/ZXD
      ZTTP(JL,JA,1) = PXNA1(IJL,JA,JK)*PXDIVA1(IJL,JA,JK)
    ENDDO
  ENDDO

  DO JL = KIDIA,KFDIA
    PTTPA1(JL,JK) = ZTTP(JL,3,1)  ! for adjoint computation
    IF (PTTPA1(JL,JK) < 0.0_JPRB) THEN
      ZTTP(JL,3,1) = 0.0_JPRB  ! for adjoint computation
    ENDIF
    ZTTP(JL,9,1) = ZTTP(JL,8,1) ! for adjoint computation
  ENDDO

!*         2.2.3   HIGHER UP
!                  ---------

  DO JKJ=IKP1,KLEV
    IKJP1=JKJ+1
    IKD2= JKJ  *NG1P1+1
    IKJ1=JKJ-JK

! for adjoint computation
    I1 = JKJ
    I2 = KLEV+JKJ
    I3 = 2*KLEV+JKJ
    I4 = 3*KLEV+JKJ
    I5 = 4*KLEV+JKJ
    I6 = 5*KLEV+JKJ
    I7 = 6*KLEV+JKJ
    I8 = 7*KLEV+JKJ
    I9 = 8*KLEV+JKJ

    DO JL = KIDIA,KFDIA
      IJL = JL - ILOOP
!      IF (JK > 1 .AND. JK < KLEV-2 .AND. (IKJP1-JK) > 3) THEN
      IF (JK > 1 .AND. (IKJP1-JK) > 3) THEN
        PCOND(IJL,JKJ,JK) = ABS(PCNTRB(JL,JK+2,IKJP1)-PCNTRB(JL,JK+1,IKJP1))
      ELSE
        PCOND(IJL,JKJ,JK) = 9999._JPRB
      ENDIF
    ENDDO

    IC=0
    LL_DO(:)=.TRUE.
    DO JL = KIDIA,KFDIA
      IJL = JL - ILOOP

!exp_A   
!      IF (PCOND(IJL,JKJ,JK) < 0.0001_JPRB) THEN
!exp_B      
!      IF (PCOND(IJL,JKJ,JK) < 0.00001_JPRB) THEN
!exp_C
      IF (PCOND(IJL,JKJ,JK) < 0.001_JPRB) THEN
        LL_DO(JL)=.FALSE.
        IC=IC+1
        PCNTRB(JL,JK,IKJP1) = PCNTRB(JL,JK+1,IKJP1)
        PDISD(JL,JK)=PDISD(JL,JK)+PCNTRB(JL,JK,IKJP1)
      ENDIF
    ENDDO

    IF (IC /= (KFDIA-KIDIA+1)) THEN

      DO JA = 1 , 8, 2
        IJA = (JA-1)*KLEV+JKJ
        IJA1= (JA  )*KLEV+JKJ
        DO JL = KIDIA,KFDIA

          IF (LL_DO(JL)) THEN
            IJL = JL - ILOOP

            PZZA(IJL,IJA,JK) = SQRT(PABCU(JL,JA,IKN)-PABCU(JL,JA,IKD2)+1.d-25)
            ZXD = PGB( JL,JA,1,JKJ) &
             &+ PZZA(IJL,IJA,JK)* (PGB( JL,JA,2,JKJ) + PZZA(IJL,IJA,JK) )
            PXNA(IJL,IJA,JK) = PGA( JL,JA,1,JKJ) &
             & + PZZA(IJL,IJA,JK)*PGA( JL,JA,2,JKJ)
            PXDIVA(IJL,IJA,JK) = 1.0_JPRB/ZXD
            ZTTP(JL,JA,IKJ1+1) = PXNA(IJL,IJA,JK)*PXDIVA(IJL,IJA,JK)

            PZZA(IJL,IJA1,JK) = &
             & SQRT(PABCU(JL,JA+1,IKN)-PABCU(JL,JA+1,IKD2)+1.d-25)
            ZXD = PGB( JL,JA+1,1,JKJ) &
             &+ PZZA(IJL,IJA1,JK)* (PGB( JL,JA+1,2,JKJ) + PZZA(IJL,IJA1,JK) )
            PXNA(IJL,IJA1,JK) = PGA( JL,JA+1,1,JKJ) &
             & + PZZA(IJL,IJA1,JK)*PGA( JL,JA+1,2,JKJ)
            PXDIVA(IJL,IJA1,JK) = 1.0_JPRB/ZXD
            ZTTP(JL,JA+1,IKJ1+1) = PXNA(IJL,IJA1,JK)*PXDIVA(IJL,IJA1,JK)
          ENDIF
        ENDDO
      ENDDO

      DO JL = KIDIA,KFDIA
        IF (LL_DO(JL)) THEN
          IJL = JL - ILOOP

          PTTPA(IJL,IKJ1+1,JK) = ZTTP(JL,3,IKJ1+1) ! for adjoint computation
          IF (PTTPA(IJL,IKJ1+1,JK) < 0.0_JPRB) THEN
            ZTTP(JL,3,IKJ1+1) = 0.0_JPRB ! for adjoint computation
          ENDIF
          ZTTP(JL,9,IKJ1+1) = ZTTP(JL,8,IKJ1+1) ! for adjoint computation
        ENDIF
      ENDDO

!      DO JA = 1, KTRAER
!        IJA = (JA-1)*KLEV+JKJ
!        DO JL = KIDIA,KFDIA
!          IF (LL_DO(JL)) THEN
!            IJL = JL - ILOOP
!            PTTA(IJL,IJA,JK) = (ZTTP(JL,JA,IKJ1)+ZTTP(JL,JA,IKJ1+1))*0.5_JPRB
!          ENDIF
!        ENDDO
!      ENDDO

      DO JA = 1, KTRAER-1,2
        DO JL = KIDIA,KFDIA
          IF (LL_DO(JL)) THEN
            IJL = JL - ILOOP
            IJA = (JA-1)*KLEV+JKJ
            IJA1= (JA  )*KLEV+JKJ

            PTTA(IJL,IJA ,JK) = (ZTTP(JL,JA  ,IKJ1) &
             & + ZTTP(JL,JA  ,IKJ1+1))*0.5_JPRB
            PTTA(IJL,IJA1,JK) = (ZTTP(JL,JA+1,IKJ1) &
             & + ZTTP(JL,JA+1,IKJ1+1))*0.5_JPRB
          ENDIF
        ENDDO
      ENDDO
      IF (MOD(KTRAER,2) /= 0) THEN
        DO JL = KIDIA,KFDIA
          IF (LL_DO(JL)) THEN
            IJL = JL - ILOOP
            IJA = (KTRAER-1)*KLEV+JKJ

            PTTA(IJL,IJA,JK) = (ZTTP(JL,KTRAER,IKJ1) &
             & + ZTTP(JL,KTRAER,IKJ1+1))*0.5_JPRB
          ENDIF
        ENDDO
      ENDIF

      DO JL = KIDIA,KFDIA
        IF (LL_DO(JL)) THEN
          IJL = JL - ILOOP

          ZWW1=PDBDT(JL,1,JKJ)*PTTA(IJL,I1,JK)
          ZWW2=PDBDT(JL,2,JKJ)*PTTA(IJL,I2,JK)*PTTA(IJL,I7,JK)
          ZWW3=PDBDT(JL,3,JKJ)*PTTA(IJL,I4,JK)*PTTA(IJL,I8,JK)
          ZWW4=PDBDT(JL,4,JKJ)*PTTA(IJL,I5,JK)*PTTA(IJL,I9,JK)
          ZWW5=PDBDT(JL,5,JKJ)*PTTA(IJL,I3,JK)
          ZWW6=PDBDT(JL,6,JKJ)*PTTA(IJL,I6,JK)
          PCNTRB(JL,JK,IKJP1)=ZWW1+ZWW2+ZWW3+ZWW4+ZWW5+ZWW6
          PDISD(JL,JK)=PDISD(JL,JK)+PCNTRB(JL,JK,IKJP1)
          IF (JK == 1) THEN
            PDWFSU(JL,1)=PDWFSU(JL,1)+ZWW1
            PDWFSU(JL,2)=PDWFSU(JL,2)+ZWW2
            PDWFSU(JL,3)=PDWFSU(JL,3)+ZWW3
            PDWFSU(JL,4)=PDWFSU(JL,4)+ZWW4
            PDWFSU(JL,5)=PDWFSU(JL,5)+ZWW5
            PDWFSU(JL,6)=PDWFSU(JL,6)+ZWW6
          ENDIF
        ENDIF
      ENDDO
    ENDIF

  ENDDO
ENDDO

!*         2.2.4   DISTANT AND BELOW LAYERS
!                  ------------------------

!*         2.2.5   FIRST LOWER LEVEL
!                  -----------------

DO JK=3,KLEV+1
  IKN=(JK-1)*NG1P1+1
  IKM1=JK-1
  IKJ=JK-2
  IKU1= IKJ  *NG1P1+1

  DO JA = 1 , 8
    DO JL = KIDIA,KFDIA
      IJL = JL - ILOOP

      PZZB1(IJL,JA,JK) = SQRT(PABCU(JL,JA,IKU1)-PABCU(JL,JA,IKN)+1.d-25)
      ZXD = PGB( JL,JA,1,IKJ) &
       & + PZZB1(IJL,JA,JK)* (PGB( JL,JA,2,IKJ) + PZZB1(IJL,JA,JK) )
      PXNB1(IJL,JA,JK) = PGA( JL,JA,1,IKJ) &
       & + PZZB1(IJL,JA,JK)*PGA( JL,JA,2,IKJ)
      PXDIVB1(IJL,JA,JK) = 1.0_JPRB/ZXD
      ZTTP(JL,JA,1) = PXNB1(IJL,JA,JK)*PXDIVB1(IJL,JA,JK)
    ENDDO
  ENDDO

  DO JL = KIDIA,KFDIA
    PTTPB1(JL,JK) = ZTTP(JL,3,1) ! for adjoint computation
    IF (PTTPB1(JL,JK) < 0.0_JPRB) THEN
      ZTTP(JL,3,1) = 0.0_JPRB ! for adjoint computation
    ENDIF
    ZTTP(JL,9,1) = ZTTP(JL,8,1) ! for adjoint computation
  ENDDO

!*         2.2.6   DOWN BELOW
!                  ----------

  DO JLK=1,IKJ
    IJKL=IKM1-JLK
    IKU2=(IJKL-1)*NG1P1+1

! for adjoint computation
    I1 = JLK
    I2 = KLEV+JLK
    I3 = 2*KLEV+JLK
    I4 = 3*KLEV+JLK
    I5 = 4*KLEV+JLK
    I6 = 5*KLEV+JLK
    I7 = 6*KLEV+JLK
    I8 = 7*KLEV+JLK
    I9 = 8*KLEV+JLK

    DO JL = KIDIA,KFDIA
      IJL = JL - ILOOP

!      IF (JK > 4 .AND. (JK-IJKL) > 3) THEN
      IF ((JK-IJKL) > 3) THEN
        PCOND(IJL,JLK,JK) = ABS(PCNTRB(JL,JK-1,IJKL)-PCNTRB(JL,JK-2,IJKL))
      ELSE
        PCOND(IJL,JLK,JK) = 9999._JPRB
      ENDIF
    ENDDO

    IC=0
    LL_DO(:)=.TRUE.
    DO JL = KIDIA,KFDIA
      IJL = JL - ILOOP

!exp_A     
!      IF (PCOND(IJL,JLK,JK) < 0.0001_JPRB) THEN
!exp_B
!      IF (PCOND(IJL,JLK,JK) < 0.00001_JPRB) THEN
!exp_C
      IF (PCOND(IJL,JLK,JK) < 0.001_JPRB) THEN
        IC=IC+1
        LL_DO(JL)=.FALSE.
        PCNTRB(JL,JK,IJKL) = PCNTRB(JL,JK-1,IJKL)
        PDISU(JL,JK)=PDISU(JL,JK)+PCNTRB(JL,JK,IJKL)
      ENDIF
    ENDDO

    IF (IC /= (KFDIA-KIDIA+1)) THEN

      DO JA = 1 , 8, 2
        IJA = (JA-1)*KLEV+JLK
        IJA1= (JA  )*KLEV+JLK
        DO JL = KIDIA,KFDIA
          IF (LL_DO(JL)) THEN
            IJL = JL - ILOOP

            PZZB(IJL,IJA,JK) = SQRT(PABCU(JL,JA,IKU2)-PABCU(JL,JA,IKN)+1.d-25)
            ZXD = PGB( JL,JA,1,IJKL) &
             & + PZZB(IJL,IJA,JK)*(PGB( JL,JA,2,IJKL) + PZZB(IJL,IJA,JK) )
            PXNB(IJL,IJA,JK) = PGA( JL,JA,1,IJKL) &
             & + PZZB(IJL,IJA,JK)*PGA( JL,JA,2,IJKL)
            PXDIVB(IJL,IJA,JK) = 1.0_JPRB/ZXD
            ZTTP(JL,JA,JLK+1) = PXNB(IJL,IJA,JK)*PXDIVB(IJL,IJA,JK)

            PZZB(IJL,IJA1,JK) = &
             & SQRT(PABCU(JL,JA+1,IKU2)-PABCU(JL,JA+1,IKN)+1.d-25)
            ZXD = PGB( JL,JA+1,1,IJKL) &
             & + PZZB(IJL,IJA1,JK)*(PGB( JL,JA+1,2,IJKL) + PZZB(IJL,IJA1,JK) )
            PXNB(IJL,IJA1,JK) = PGA( JL,JA+1,1,IJKL) &
             & + PZZB(IJL,IJA1,JK)*PGA( JL,JA+1,2,IJKL)
            PXDIVB(IJL,IJA1,JK) = 1.0_JPRB/ZXD
            ZTTP(JL,JA+1,JLK+1) = PXNB(IJL,IJA1,JK)*PXDIVB(IJL,IJA1,JK)
          ENDIF
        ENDDO
      ENDDO

      DO JL = KIDIA,KFDIA
        IF (LL_DO(JL)) THEN
          IJL = JL - ILOOP

          PTTPB(IJL,JLK+1,JK) = ZTTP(JL,3,JLK+1) ! for adjoint computation
          IF (PTTPB(IJL,JLK+1,JK) < 0.0_JPRB) THEN
            ZTTP(JL,3,JLK+1) = 0.0_JPRB ! for adjoint computation
          ENDIF
          ZTTP(JL,9,JLK+1) = ZTTP(JL,8,JLK+1) ! for adjoint computation
        ENDIF
      ENDDO

!      DO JA = 1, KTRAER
!        DO JL = KIDIA,KFDIA
!          IF(LL_DO(JL))THEN
!            IJL = JL - ILOOP
!            IJA = (JA-1)*KLEV+JLK
!            PTTB(IJL,IJA,JK) = (ZTTP(JL,JA,JLK)+ZTTP(JL,JA,JLK+1))*0.5_JPRB
!          ENDIF
!        ENDDO
!      ENDDO

      DO JA = 1, KTRAER-1,2
        DO JL = KIDIA,KFDIA
          IF (LL_DO(JL)) THEN
            IJL = JL - ILOOP
            IJA = (JA-1)*KLEV+JLK
            IJA1= (JA  )*KLEV+JLK

            PTTB(IJL,IJA ,JK) = &
             & (ZTTP(JL,JA  ,JLK)+ZTTP(JL,JA  ,JLK+1))*0.5_JPRB
            PTTB(IJL,IJA1,JK) = &
             & (ZTTP(JL,JA+1,JLK)+ZTTP(JL,JA+1,JLK+1))*0.5_JPRB
          ENDIF
        ENDDO
      ENDDO
      IF (MOD(KTRAER,2) /= 0) THEN
        DO JL = KIDIA,KFDIA
          IF (LL_DO(JL)) THEN
            IJL = JL - ILOOP 
            IJA = (KTRAER-1)*KLEV+JLK
            PTTB(IJL,IJA,JK) = (ZTTP(JL,KTRAER,JLK) &
             & + ZTTP(JL,KTRAER,JLK+1))*0.5_JPRB
          ENDIF
        ENDDO
      ENDIF

      DO JL = KIDIA,KFDIA
        IF (LL_DO(JL)) THEN
          IJL = JL - ILOOP
          ZWD1 = PDBDT(JL,1,IJKL)*PTTB(IJL,I1,JK)
          ZWD2 = PDBDT(JL,2,IJKL)*PTTB(IJL,I2,JK)*PTTB(IJL,I7,JK)
          ZWD3 = PDBDT(JL,3,IJKL)*PTTB(IJL,I4,JK)*PTTB(IJL,I8,JK)
          ZWD4 = PDBDT(JL,4,IJKL)*PTTB(IJL,I5,JK)*PTTB(IJL,I9,JK)
          ZWD5 = PDBDT(JL,5,IJKL)*PTTB(IJL,I3,JK)
          ZWD6 = PDBDT(JL,6,IJKL)*PTTB(IJL,I6,JK)
          PCNTRB(JL,JK,IJKL) = ZWD1+ZWD2+ZWD3+ZWD4+ZWD5+ZWD6
          PDISU(JL,JK)=PDISU(JL,JK)+PCNTRB(JL,JK,IJKL)
        ENDIF
      ENDDO

    ENDIF

  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LWVDR',1,ZHOOK_HANDLE)
END SUBROUTINE LWVDR
