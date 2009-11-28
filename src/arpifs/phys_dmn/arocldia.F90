SUBROUTINE AROCLDIA(KIDIA,KFDIA, KLON, KLEV,&
                   & PUCLS, PVCLS, PTKE, PAPHIFM, POROG,&
                   & PUGST, PVGST)

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHY2  , ONLY : FACRAF, HTKERAF
USE YOMCST   , ONLY : RG

#ifdef DOC

!**** *AROCLDIA*  - Compute some PBL Diags  -

!     PURPOSE.
!     --------
!        To Compute some PBl diags 
!                   * Wind gusts from PBL wind and Tke
!**   INTERFACE.
!     ----------
!       *CALL* *AROCLDIA*

!        EXPLICIT ARGUMENTS
!        --------------------
!            INPUT :
!        KIDIA   : start of work
!        KFDIA   : end of work
!        KLON    : depth of work
!        KLEV    : number of levels
!        PUCLS   : X-CLS WIND (KLON)
!        PVCLS   : Y-CLS WIND (KLON)
!        PTKE    : TKE (KLON,KLEV)
!        PAPHIFM : GEOPOTENTIAL ON FULL-LEVELS
!        POROG   : g * OROGRAPHY
!            OUTPUT:
!        PUGST    : X- WIND GUST (KLON)
!        PVGST    : Y- WIND GUST (KLON)

!        IMPLICIT ARGUMENTS
!        --------------------
!           NONE

!     METHOD.
!     -------
!        Consider That winds gust are // to cls wind. Consider Tke to
!        increment the cls wind to obtain wind gust. Formulation first
!        implemented and tested in the meso-Nh diags for the 1999
!        storms.

!     EXTERNALS.
!     ----------
   
!     REFERENCE.
!     ----------
!        None

!     AUTHOR.
!     -------
!        Gwenaelle Hello *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 07-04-18
!        S. Riette    : 2009-03-25 HTKERAF and FACRAF are introduced
!        E. Bazile et Y. Seity : 2009-07-16 vectorisation
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA,KFDIA,KLON,KLEV
REAL(KIND=JPRB), INTENT(IN) :: PUCLS(KLON), PVCLS(KLON), POROG(KLON)
REAL(KIND=JPRB), INTENT(OUT) :: PUGST(KLON), PVGST(KLON)
REAL(KIND=JPRB), INTENT(IN) :: PTKE(KLON,KLEV), PAPHIFM(KLON,KLEV)

INTEGER (KIND=JPIM) :: JLON, JLEV
INTEGER (KIND=JPIM) :: JJLEVM1(KLON),JLEVM1(KLON)
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZALPHA, ZVCLS, ZZ, ZEPS

IF (LHOOK) CALL DR_HOOK('AROCLDIA',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

ZEPS=1.E-6_JPRB
JLEVM1(:)=0

! Recherche du niveau JLEV juste au dessus de HTKERAF
DO JLEV=KLEV,1,-1
   DO JLON=KIDIA, KFDIA
      ZZ=PAPHIFM(JLON,JLEV)-POROG(JLON) - HTKERAF*RG
      JJLEVM1(JLON)=MAX(0._JPRB,SIGN(1._JPRB,ZZ))*JLEV
      JLEVM1(JLON)=MAX(JJLEVM1(JLON),JLEVM1(JLON))
   ENDDO
ENDDO


DO JLON=KIDIA, KFDIA
!  Cas ou HTKERAF est en dessous du niveau KLEV donc extrapolation
   JLEVM1(JLON)=MIN(JLEVM1(JLON),KLEV-1)
   ZVCLS=MAX(ZEPS,PUCLS(JLON)**2+PVCLS(JLON)**2)
   ZALPHA = PTKE(JLON,JLEVM1(JLON))*(HTKERAF*RG+POROG(JLON)-PAPHIFM(JLON,JLEVM1(JLON)+1))- &
           & PTKE(JLON,JLEVM1(JLON)+1)*(HTKERAF*RG+POROG(JLON)-PAPHIFM(JLON,JLEVM1(JLON)  ))
   ZALPHA = MAX(ZEPS,ZALPHA / ( PAPHIFM(JLON,JLEVM1(JLON)) - PAPHIFM(JLON,JLEVM1(JLON)+1) ))
   ZALPHA = ZALPHA/ZVCLS
   ZALPHA =1.0_JPRB + FACRAF * SQRT(ZALPHA)
   PUGST(JLON)=ZALPHA * PUCLS(JLON)
   PVGST(JLON)=ZALPHA * PVCLS(JLON)
ENDDO

!DO JLON=KIDIA, KFDIA
!    ZVCLS=PUCLS(JLON)**2+PVCLS(JLON)**2
!    IF (ZVCLS /= 0._JPRB) THEN
!      JLEV=KLEV
!      DO WHILE (JLEV>0 .AND. HTKERAF*RG > PAPHIFM(JLON,JLEV)-POROG(JLON) )
!        JLEV = JLEV - 1
!      ENDDO
!      IF (JLEV == KLEV) THEN
!        JLEV=KLEV-1
!      ENDIF
!      ZALPHA = PTKE(JLON,JLEV)*(HTKERAF*RG+POROG(JLON)-PAPHIFM(JLON,JLEV+1))- &
!           & PTKE(JLON,JLEV+1)*(HTKERAF*RG+POROG(JLON)-PAPHIFM(JLON,JLEV  ))
!      ZALPHA = ZALPHA / ( PAPHIFM(JLON,JLEV) - PAPHIFM(JLON,JLEV+1) )
!      IF (ZALPHA < 0._JPRB) THEN
!        ZALPHA=0._JPRB
!      ENDIF
!      ZALPHA = ZALPHA/ZVCLS
!      ZALPHA =1.0_JPRB + FACRAF * SQRT(ZALPHA)
!    ELSE
!      ZALPHA=0._JPRB 
!    ENDIF
!    PUGST(JLON)=ZALPHA * PUCLS(JLON)
!    PVGST(JLON)=ZALPHA * PVCLS(JLON)
!ENDDO        
IF (LHOOK) CALL DR_HOOK('AROCLDIA',1,ZHOOK_HANDLE)

END SUBROUTINE AROCLDIA

