SUBROUTINE ESPCPL(KDLON,KDGLG,KFLEVG,KSTA,KEND,KOFF,&
 & KNVALUE,KMVALUE,KMPSP_Q,KNEK0,KNEK1,KNEN1,KNEN2,LDSPNUSPDL,LDSPQ, &
 & PSPNUDVOR,PSPNUDDIV,PSPNUDT,PSPNUDQ,PSPNUDSP, &
 & PSPVOR3G,PSPDIV3G,PSPT3G,PSPGFL3G,PSPSP3G, &
 & PSPVORG,PSPDIVG,PSPTG,PSPGFL,PSPSPG)

!**** *ESPCPL* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN: SPECTRAL NUDGING

!     Purpose.
!     --------
!      Forcing a LAM by external boundary conditions: spectral nudging.

!      Provisional version working on individual GMV and GFL.
!      No spectral nudging on NH GMV.
!      No spectral nudging on GFL other than specific humidity.

!**   Interface.
!     ----------
!        *CALL* *ESPCPL(...)

!        Explicit arguments :
!        --------------------
!         INPUT:
!          KDLON          : Number of longitudes.
!          KDGLG          : Number of latitudes.
!          KFLEVG         : Number of model levels.
!          KSTA           : First column processed
!          KEND           : Last columns processed
!          KOFF           : Offset for arrays KMVALUE and KNVALUE
!          KNVALUE        : total wavenumber n = KNVALUE(jse)
!          KMVALUE        : zonal wavenumber m = KMVALUE(jse)
!          KMPSP_Q        : position of humidity in GFL spectral arrays.
!          KNEK0,KNEK1    : lower and upper limits for total wavenumber for spectral nudging.
!          KNEN1,KNEN2    : lower and upper model levels for spectral nudging.
!          LDSPNUSPDL     : says that my V-set processor treats surface pressure.
!          LDSPQ          : spectral representation of specific humidity.
!          PSPNUD[X]      : spectral nudging coefficient for variable X.
!          PSP[X]3G       : external boundary conditions for variable X.

!         INOUT:
!          PSP[X]G        : variable X.

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      K. Yessad and R. Radu (after ESPCHOR code). 
!      Original: march 2011.

!     Modifications.
!     --------------
!     F.Voitus   feb-2012 : modify lon-lat dependancy to allow academic run 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGLG
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF
INTEGER(KIND=JPIM),INTENT(IN)    :: KNVALUE(:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMVALUE(:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMPSP_Q
INTEGER(KIND=JPIM),INTENT(IN)    :: KNEK0
INTEGER(KIND=JPIM),INTENT(IN)    :: KNEK1
INTEGER(KIND=JPIM),INTENT(IN)    :: KNEN1
INTEGER(KIND=JPIM),INTENT(IN)    :: KNEN2
LOGICAL           ,INTENT(IN)    :: LDSPNUSPDL
LOGICAL           ,INTENT(IN)    :: LDSPQ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDVOR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDDIV
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDQ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDSP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPVOR3G(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDIV3G(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT3G(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPGFL3G(:,:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSP3G(:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVORG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(:) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IM, IN, JLEV, JSP

REAL(KIND=JPRB) :: ZD(KSTA:KEND), ZD2(KSTA:KEND)
REAL(KIND=JPRB) :: ZALN, ZALVOR, ZALDIV, ZALT, ZALQ, ZALSP
REAL(KIND=JPRB) :: ZALNLEV(KFLEVG)
REAL(KIND=JPRB) :: ZINVNDLON, ZINVNEK

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPCPL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    Preliminary calculations 
!              ------------------------

! ky: could be done in SUELAP (ZD can become a new YEMLAP variable).
ZINVNDLON=1._JPRB/REAL(KDLON,JPRB)
DO JSP=KSTA,KEND
  IM=KMVALUE(JSP+KOFF)
  IN=KNVALUE(JSP+KOFF)
  ZD(JSP)=(REAL(IM*KDGLG,JPRB)*ZINVNDLON)**2+REAL(IN**2,JPRB)
ENDDO

! ky: could be done under YEMLBC_MODEL (ZALNLEV and ZD2 become two new variables of YEMLBC_MODEL)
DO JLEV=1,KFLEVG
  ZALNLEV(JLEV)=MIN(1.0_JPRB,MAX(0.0_JPRB,REAL(KNEN2-JLEV,JPRB)/REAL(KNEN2-KNEN1,JPRB)))
ENDDO
ZINVNEK=1._JPRB/REAL(KNEK1**2-KNEK0**2,JPRB)
DO JSP=KSTA,KEND
  ZD2(JSP)=MIN(1.0_JPRB,MAX(0.0_JPRB,(REAL(KNEK1**2,JPRB)-ZD(JSP))*ZINVNEK))
ENDDO

!     ------------------------------------------------------------------

!*       2.    Spectral nudging
!              ----------------

! part 2 does not use KDLON,KDGLG,KMVALUE,KNVALUE,KNEK0,KNEK1,KNEN1,KNEN2

! GMV:
DO JLEV=1,KFLEVG
  DO JSP=KSTA,KEND
    ZALN=ZALNLEV(JLEV)*ZD2(JSP)
    ! Vorticity
    ZALVOR=ZALN*PSPNUDVOR/(1.0_JPRB+ZALN*PSPNUDVOR)
    PSPVORG(JLEV,JSP)=(1.0_JPRB-ZALVOR)*PSPVORG(JLEV,JSP)+ZALVOR*PSPVOR3G(JLEV,JSP)
    ! Divergence
    ZALDIV=ZALN*PSPNUDDIV/(1.0_JPRB+ZALN*PSPNUDDIV)
    PSPDIVG(JLEV,JSP)=(1.0_JPRB-ZALDIV)*PSPDIVG(JLEV,JSP)+ZALDIV*PSPDIV3G(JLEV,JSP)
    ! Temperature
    ZALT=ZALN*PSPNUDT/(1.0_JPRB+ZALN*PSPNUDT)
    PSPTG(JLEV,JSP)=(1.0_JPRB-ZALT)*PSPTG(JLEV,JSP)+ZALT*PSPT3G(JLEV,JSP)
  ENDDO
ENDDO

! GMVS:
IF (LDSPNUSPDL) THEN
  ! Surface pressure
  DO JSP=KSTA,KEND
    ZALN=ZD2(JSP)
    ZALSP=ZALN*PSPNUDSP/(1.0_JPRB+ZALN*PSPNUDSP)
    PSPSPG(JSP)=(1.0_JPRB-ZALSP)*PSPSPG(JSP) + ZALSP*PSPSP3G(JSP)
  ENDDO
ENDIF

! GFL:
IF (LDSPQ) THEN
  DO JLEV=1,KFLEVG
    DO JSP=KSTA,KEND
      ZALN=ZALNLEV(JLEV)*ZD2(JSP)
      ! Specific Humidity
      ZALQ=ZALN*PSPNUDQ/(1.0_JPRB+ZALN*PSPNUDQ)
      PSPGFL(JLEV,JSP,KMPSP_Q)=(1.0_JPRB-ZALQ)*PSPGFL(JLEV,JSP,KMPSP_Q)+ZALQ*PSPGFL3G(JLEV,JSP,KMPSP_Q)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCPL',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCPL
