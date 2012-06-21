#ifdef RS6K
@PROCESS HOT NOSTRICT
#endif
SUBROUTINE SRTM_VRTQDR &
 &(KIDIA, KFDIA, KLEV , KW,&
 & PREF , PREFD, PTRA , PTRAD,&
 & PDBT , PRDND, PRUP , PRUPD , PTDBT,&
 & PFD  , PFU  , PRMU0 &
 & )  

!**** *SRTM_VRTQDR* - VERTICAL QUADRATURE

!     PURPOSE.
!     --------

!          THIS ROUTINE PERFORMS THE VERTICAL INTEGRATION

!**   INTERFACE.
!     ----------

!          *SRTM_VRTQDR* IS CALLED FROM *SRTM_SPCVRT*

!        IMPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===
!     ==== OUTPUTS ===

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE ECMWF RESEARCH DEPARTMENT
!        DOCUMENTATION, AND FOUQUART AND BONNEL (1980)

!     AUTHOR.
!     -------
!        from Howard Barker
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 02-10-04
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        D.Salmond  31-Oct-2007 Vector version in the style of RRTM from Meteo France & NEC
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARSRTM  , ONLY : JPLAY, JPGPT 

!USE YOESWN   , ONLY : NDBUG

IMPLICIT NONE

!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA, KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KW(KIDIA:KFDIA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREF(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREFD(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTRA(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTRAD(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBT(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRDND(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRUP(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRUPD(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTDBT(KIDIA:KFDIA,JPLAY+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PFD(KIDIA:KFDIA,JPLAY+1,JPGPT) 
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PFU(KIDIA:KFDIA,JPLAY+1,JPGPT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRMU0(KIDIA:KFDIA)
!     ------------------------------------------------------------------

!              ------------

REAL(KIND=JPRB) :: ZTDN(KIDIA:KFDIA,JPLAY+1)  

INTEGER(KIND=JPIM) :: IKP, IKX, JK, JL

REAL(KIND=JPRB) :: ZREFLECT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

! PREF(JK)   direct reflectance
! PREFD(JK)  diffuse reflectance
! PTRA(JK)   direct transmittance
! PTRAD(JK)  diffuse transmittance

! PDBT(JK)   layer mean direct beam transmittance
! PTDBT(JK)  total direct beam transmittance at levels

IF (LHOOK) CALL DR_HOOK('SRTM_VRTQDR',0,ZHOOK_HANDLE)

!-- link lowest layer with surface

DO JL = KIDIA, KFDIA
  IF (PRMU0(JL) > 0.0_JPRB) THEN
    ZREFLECT=1.0_JPRB / (1.0_JPRB -PREFD(JL,KLEV+1)*PREFD(JL,KLEV))
    PRUP(JL,KLEV)=PREF(JL,KLEV)+(PTRAD(JL,KLEV)* &
     & ((PTRA(JL,KLEV)-PDBT(JL,KLEV))*PREFD(JL,KLEV+1)+ &
     & PDBT(JL,KLEV)*PREF(JL,KLEV+1)))*ZREFLECT
    PRUPD(JL,KLEV)=PREFD(JL,KLEV)+PTRAD(JL,KLEV)* &
     & PTRAD(JL,KLEV)*PREFD(JL,KLEV+1)*ZREFLECT
  ENDIF
ENDDO

!-- pass from bottom to top 

DO JK=1,KLEV-1
  DO JL = KIDIA, KFDIA
    IF (PRMU0(JL) > 0.0_JPRB) THEN
      IKP=KLEV+1-JK                       
      IKX=IKP-1
      ZREFLECT=1.0_JPRB / (1.0_JPRB -PRUPD(JL,IKP)*PREFD(JL,IKX))
      PRUP(JL,IKX)=PREF(JL,IKX)+(PTRAD(JL,IKX)* &
       & ((PTRA(JL,IKX)-PDBT(JL,IKX))*PRUPD(JL,IKP)+ &
       & PDBT(JL,IKX)*PRUP(JL,IKP)))*ZREFLECT
      PRUPD(JL,IKX)=PREFD(JL,IKX)+PTRAD(JL,IKX)* &
       & PTRAD(JL,IKX)*PRUPD(JL,IKP)*ZREFLECT

    ENDIF
  ENDDO
ENDDO

!-- upper boundary conditions

DO JL = KIDIA, KFDIA
  IF (PRMU0(JL) > 0.0_JPRB) THEN
    ZTDN(JL,1)=1.0_JPRB
    PRDND(JL,1)=0.0_JPRB
    ZTDN(JL,2)=PTRA(JL,1)
    PRDND(JL,2)=PREFD(JL,1)
  ENDIF
ENDDO

!-- pass from top to bottom

DO JK=2,KLEV
  DO JL = KIDIA, KFDIA
    IF (PRMU0(JL) > 0.0_JPRB) THEN
      IKP=JK+1
      ZREFLECT=1.0_JPRB / (1.0_JPRB -PREFD(JL,JK)*PRDND(JL,JK))
      ZTDN(JL,IKP)=PTDBT(JL,JK)*PTRA(JL,JK)+ &
       & (PTRAD(JL,JK)*((ZTDN(JL,JK)-PTDBT(JL,JK))+ &
       & PTDBT(JL,JK)*PREF(JL,JK)*PRDND(JL,JK))) * ZREFLECT
      PRDND(JL,IKP)=PREFD(JL,JK)+PTRAD(JL,JK)*PTRAD(JL,JK) &
       & *PRDND(JL,JK)*ZREFLECT

    ENDIF
  ENDDO
ENDDO

!-- up and down-welling fluxes at levels

DO JK=1,KLEV+1
  DO JL = KIDIA, KFDIA
    IF (PRMU0(JL) > 0.0_JPRB) THEN
      ZREFLECT=1.0_JPRB / (1.0_JPRB - PRDND(JL,JK)*PRUPD(JL,JK))
      PFU(JL,JK,KW(JL))=(PTDBT(JL,JK)*PRUP(JL,JK) + &
       & (ZTDN(JL,JK)-PTDBT(JL,JK))*PRUPD(JL,JK))*ZREFLECT
      PFD(JL,JK,KW(JL))=PTDBT(JL,JK) + (ZTDN(JL,JK)-PTDBT(JL,JK)+ &
       & PTDBT(JL,JK)*PRUP(JL,JK)*PRDND(JL,JK))*ZREFLECT
    ENDIF
  ENDDO
ENDDO
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SRTM_VRTQDR',1,ZHOOK_HANDLE)
END SUBROUTINE SRTM_VRTQDR

