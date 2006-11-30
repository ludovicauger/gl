SUBROUTINE ESPNHSIAD(&
 ! --- INPUT -----------------------------------------------------------------
 & CDCONF,KM,KSTA,KEND,LDONEM, &
 ! --- INOUT -----------------------------------------------------------------
 & PSPVORG,PSPDIVG,PSPTG,PSPSPG,PSPSPDG,PSPSVDG)

!**** *ESPNHSIAD* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN - ADJOINT
!                   SI SCHEME FOR NH MODEL

!     Purpose.
!     --------
!       Compute the adjoint of the celebrated spectral part of the equations:
!        semi-implicit correction for NH model

!    The adjoint code for "LVERFLT=T" is not coded.

!**   Interface.
!     ----------
!        *CALL* *ESPNHSIAD(...)

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          CDCONF      - configuration (see doc.)
!          KM          - Zonal wavenumber
!          KSTA        - First column processed
!          KEND        - Last column processed
!          LDONEM      - T if only one m if processed
!        * INPUT/OUTPUT:
!          PSPVORG     - Vorticity columns
!          PSPDIVG     - Divergence columns
!          PSPTG       - Temperature columns
!          PSPSPG      - Surface Pressure
!          PSPSPDG     - Pressure departure variable columns
!          PSPSVDG     - Vertical divergence variable columns

!     Method.
!     -------
!       There is a great description in ESPCM

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi (original, July 1995)
!        Karim YESSAD (Feb 2005, moving NH SI part in ESPNHSIAD)

!     Modifications.
!     --------------
!        K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD     ,RG
USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF
USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LSITRIC
USE YOMDYNA  , ONLY : NVDVAR
USE YOMDYN   , ONLY : SIMO     ,SIMI     ,SIFACI   ,&
 & SITR     ,SITRA    ,SIVP     ,&
 & TDT      ,BETADT   ,VESL     ,XIDT     ,&
 & LIMPF
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : RLEPDIM  ,NPME     ,MVALUE
USE YOMGEM   , ONLY : RSTRET

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KM
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
LOGICAL           ,INTENT(IN)    :: LDONEM
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVORG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPDG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSVDG(NFLEVG,KSTA:KEND)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZZSPVORG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPDIVG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPTG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSPG(KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSPDG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSVDG(NFLEVG,KSTA:KEND)

REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)
REAL(KIND=JPRB) :: ZSDIVP(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSPDIVP(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSVED(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZR2D(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZR1D(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSRHS(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZWORK(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSRHS2(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSNHP(NFLEVG,KSTA:KEND)

INTEGER(KIND=JPIM) :: IM, IN, IOFF, ISP, ISPCOL, JLEV, JSP

REAL(KIND=JPRB) :: ZBDT, ZBDT2, ZRRT, ZCC, ZBTCM, ZBTCMH

LOGICAL :: LL3D,LLDOSI,LLESIDG

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "mxmaop.intfb.h"
#include "sevead.intfb.h"
#include "siddad.intfb.h"
#include "sigamad.intfb.h"
#include "siptpad.intfb.h"
#include "sitnuad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSIAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

LL3D=(NCONF == 1.OR.NCONF == 131.OR.NCONF == 401 &
 & .OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)
LLDOSI=LL3D.AND.(CDCONF == 'A'.OR.CDCONF == 'I'.OR.&
 & CDCONF == 'S' .OR. CDCONF == 'T')

! future LESIDG: like LSIDG but for ALADIN in the case where:
!  - large domain where the variations of the mapping factor M are large.
!  - type of projections where M is quasi constant on a latitude and
!    M can be written as a low order polynomial of mu=sin(latitude).
LLESIDG=.FALSE.

IF (LIMPF) CALL ABOR1(' ESPNHSIAD: LIMPF=T not yet available in ALADIN')
IF (LSITRIC) CALL ABOR1(' ESPNHSIAD: LSITRIC=T not yet available in ALADIN')

!     ------------------------------------------------------------------

!*       3.    MEMORY TRANSFER.
!              ----------------

IF (LL3D) THEN
  IF (LIMPF) ZZSPVORG(1:NFLEVG,KSTA:KEND)=PSPVORG(1:NFLEVG,KSTA:KEND)
  ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
  ZZSPTG  (1:NFLEVG,KSTA:KEND)=PSPTG  (1:NFLEVG,KSTA:KEND)
  ZZSPSPG (         KSTA:KEND)=PSPSPG (         KSTA:KEND)
  ZZSPSPDG(1:NFLEVG,KSTA:KEND)=PSPSPDG(1:NFLEVG,KSTA:KEND)
  ZZSPSVDG(1:NFLEVG,KSTA:KEND)=PSPSVDG(1:NFLEVG,KSTA:KEND)
  ! NVDVAR=4 not yet coded.
ENDIF

!     ------------------------------------------------------------------

!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

IF (LLDOSI) THEN
                                                                                
  !*        2.1  Preliminary initialisations.
                                                                                
  IF (LDONEM) THEN
    IOFF=NPTRSVF(MYSETV)-1
  ELSE
    IOFF=NPTRSV(MYSETV)-1
  ENDIF
  ISPCOL=KEND-KSTA+1
                                                                                
  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*(1.0_JPRB+XIDT)
    ELSE
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*BETADT
    ENDIF
  ELSE
    ZBDT=0.5_JPRB*TDT*BETADT
  ENDIF
  ZBDT2=(ZBDT*RSTRET)**2
  ZRRT =  1.0_JPRB/(RD*SITR)
  ZCC  =  RCPD/RCVD
  ZBTCM=  ZBDT*ZBDT*RD*SITR*ZCC*RSTRET*RSTRET
  ZBTCMH= ZBTCM*RG*RG*ZRRT*ZRRT

  ZST   = 0.0_JPRB
  ZSNHP = 0.0_JPRB
  ZSP   = 0.0_JPRB
  ZWORK = 0.0_JPRB
  ZSRHS = 0.0_JPRB
  ZR1D  = 0.0_JPRB
  ZSDIV = 0.0_JPRB
  ZSVED = 0.0_JPRB
  ZR2D  = 0.0_JPRB

  !*       2.6  Increment vorticity for case LIMPF=T

  ! IF (LIMPF) THEN
  !   LIMPF not yet coded in ALADIN.
  ! ENDIF

  !*        2.5  Recover the other prognostic variables
  !              (successively D, T, "spd" and log(prehyds)).

  ! * Provides log(prehyds)(t+dt) (in ZZSPSPG).
  #ifdef SX4
!cdir nodep
  #endif
  DO JSP=KSTA,KEND
    ZSP(JSP)=ZSP(JSP)-ZBDT*ZZSPSPG(JSP)
  ENDDO

  ! * Provides T(t+dt) (in ZZSPTG) and spd(t+dt) (in ZZSPSPDG).
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*ZZSPTG(JLEV,JSP)
      ZSNHP(JLEV,JSP)=ZSNHP(JLEV,JSP)-ZBDT*ZZSPSPDG(JLEV,JSP)
    ENDDO
  ENDDO

  ! * Treatment of the case NVDVAR=4: not yet coded.

  ! * Provides some intermediate quantities allowing to compute
  !   T(t+dt) (in ZST), log(prehyds)(t+dt) (in ZSP), spd(t+dt) (in ZSNHP).
  CALL SIPTPAD(1,NFLEVG,ZWORK,ZZSPSVDG,ZSNHP,ZST,ZSP,ISPCOL)

  ! * Provides Mbar**2 D'(t+dt).
  IF (LLESIDG) THEN
    ! LESIDG not yet coded.
    ! Adjoint of the following operations:
    ! Apply a spectral multiplication by M**2
    ! (CALL MXPTMA using SCGMAP, see SPCSIAD).
  ELSE
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)+ZWORK(JLEV,JSP)*RSTRET*RSTRET
        ZWORK(JLEV,JSP)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

  ! * Provides D'(t+dt).
  IF (LLESIDG) THEN
    ! LESIDG not yet coded.
    ! Adjoint of the following operations:
    ! Divide by the pentadiagonal operator
    ! [I - beta**2 (Delta t)**2 vnabla'**2 C**2 M**2]
    ! (LU decomposition to be done in SUNHHEG,
    ! calls to MXTURS or MXTURE according to KM to be done).
    ! For the KM where "RLEPDIM" is never 0
    ! it is desirable to work with the symmetric
    ! operator [vnabla'**(-2) - beta**2 (Delta t)**2 C**2 M**2]
    ! after having multiplied the RHS "ZSRHS" by "RLEPINM".
  ELSE
    ! * Division by the diagonal operator
    !   [I - beta**2 (Delta t)**2 vnabla'**2 C**2 RSTRET**2].
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        ZSRHS(JLEV,JSP)=ZSRHS(JLEV,JSP)+&
         & ZZSPDIVG(JLEV,JSP)/(1.0_JPRB-ZBTCM*RLEPDIM(ISP))  
        ZZSPDIVG(JLEV,JSP)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

  ! * Provides
  !   " beta**2 (Delta t)**2 vnabla'**2 (- SITR Gamma + C**2) d(t+dt)
  !   + Dprim_star_star "
  !   in array ZSRHS.
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZZSPSVDG(JLEV,JSP)=ZZSPSVDG(JLEV,JSP)+ZSRHS(JLEV,JSP)&
       & *RD*ZCC*SITR*ZBDT*ZBDT*RLEPDIM(ISP)  
      ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)-ZSRHS(JLEV,JSP)&
       & *SITR*ZBDT*ZBDT*RLEPDIM(ISP)  
      ZR1D(JLEV,JSP)=ZR1D(JLEV,JSP)+ZSRHS(JLEV,JSP)
      ZSRHS(JLEV,JSP)=0.0_JPRB
    ENDDO
  ENDDO

  ! * Provides "Gamma d(t+dt)" in array ZWORK.
  CALL SIGAMAD(1,NFLEVG,ZWORK,ZZSPSVDG,ZSP,ISPCOL)
  DO JSP=KSTA,KEND
    ZSP(JSP) = 0.0_JPRB
  ENDDO

!*        2.4  Solve Helmholtz equation

  IF (LSITRIC) THEN
    ! LSITRIC not yet coded in ALADIN.
  ELSE

    !        Vertical eigenmodes space --> current space.
                                                                                
    CALL MXMAOP(SIMO,NFLEVG,1,ZZSPSVDG,1,NFLEVG,ZSPDIVP,1,NFLEVG,&
     & NFLEVG,NFLEVG,ISPCOL)

    !           Inversion of Helmholtz equation itself.
                                                                                
    IF (LLESIDG) THEN
      ! LESIDG not yet coded.
      ! Adjoint of the following operations:
      ! - memory transfer zsdivp -> zsdivpl
      ! - km such as "n always >0": call to MXTURS, result in zspdivpl
      ! - km such as "n can be 0": two calls to MXTURE, result in zspdivpl
      ! - memory transfer zspdivpl -> zzspsvdg
    ELSE
                                                                                
      !             Case with NO Stretching :
                                                                                
      IF (LIMPF) THEN
        ! LIMPF not yet coded in ALADIN.
      ELSE
                                                                                
        !                 Inversion of a diagonal system (Helmholtz equation)
        !                 --> (SIMI*DIVprim(t+dt)).
                                                                                
        DO JLEV=1,NFLEVG
          #ifdef SX4
!cdir nodep
          #endif
          DO JSP=KSTA,KEND
            IN=NVALUE(JSP+IOFF)
            IM=MVALUE(JSP+IOFF)
            ISP=NPME(IM)+IN
            ZSDIVP(JLEV,JSP)=ZSPDIVP(JLEV,JSP)&
             & /(1.0_JPRB-ZBDT2*SIVP(JLEV)*RLEPDIM(ISP))
          ENDDO
        ENDDO
      ENDIF
    ENDIF

    !           Current space --> vertical eigenmodes space.

    CALL MXMAOP(SIMI,NFLEVG,1,ZSDIVP,1,NFLEVG,ZSRHS,1,NFLEVG,&
     & NFLEVG,NFLEVG,ISPCOL)

  ENDIF

  ZZSPSVDG(:,:)=0.0_JPRB

  !*        2.3  Computes right-hand side of Helmholtz equation.

  !        Particular treatment for LIMPF=T.
  !        Careful : LIMPF assumes all n-values are available !

  ! IF (LIMPF) THEN
  !   LIMPF not yet coded in ALADIN.
  ! ENDIF

  ! * Multiply by array SIFACI to obtain the RHS of the Helmholtz eqn,
  !   stored in ZSRHS.
  CALL MXMAOP(SIFACI,NFLEVG,1,ZSRHS,1,NFLEVG,ZSRHS2,1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)

  ! * Provides "SIFAC * RHS of the Helmholtz eqn" in ZSRHS2.
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)-ZBTCMH*(SITR/SITRA)*ZSRHS2(JLEV,JSP)
      ZSVED(JLEV,JSP)=ZSVED(JLEV,JSP)+ZSRHS2(JLEV,JSP)
      ZSRHS(JLEV,JSP)=ZSRHS(JLEV,JSP)+ZBTCMH*(SITR/SITRA)*ZSRHS2(JLEV,JSP)
    ENDDO
  ENDDO

  ! * Provides
  !   "[I - beta**2 (Delta t)**2 C**2 Mbar**2 vnabla'**2] Dcha_star_star"
  !   in ZSVED.
  IF (LLESIDG) THEN
    ! LESIDG not yet coded.
    ! Adjoint of the following operations:
    ! First compute ZR3D=ZR2D*RLEPDIM.
    ! Multiply ZR3D by M**2 (CALL MXPTMA using SCGMAP, see SPCSI),
    !  put the result in a separate array ZR4D.
    ! Compute ZSVED using ZR2D and ZR4D:
    !  ZSVED=ZR2D-(ZBTCM/(RSTRET*RSTRET))*ZR4D.
  ELSE
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        ZR2D(JLEV,JSP)=ZR2D(JLEV,JSP)+ZSVED(JLEV,JSP)*&
         & (1.0_JPRB-ZBTCM*RLEPDIM(ISP))  
        ZSVED(JLEV,JSP)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

  ! * Provides "LLstar Tau Dprim_star_star" (mult by a constant coefficient)
  !   in ZWORK.
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)*RCVD*ZRRT
    ENDDO
  ENDDO
  CALL SEVEAD(1,NFLEVG,ZST,ZWORK,ISPCOL)

  ! * Provides "Tau Dprim_star_star" (mult by a constant coefficient) in ZST.
  CALL SITNUAD(1,NFLEVG,ZR1D,ZST,ZSP,ISPCOL)

  ! * Provides "LLstar Dprim_star_star" (mult by a constant coefficient)
  !   in ZSRHS.
  CALL SEVEAD(1,NFLEVG,ZR1D,ZSRHS,ISPCOL)

  IF (LLESIDG) THEN
    ! LESIDG not yet coded.
    ! Adjoint of the following operations:
    ! Multiply ZR1D by M**2 (CALL MXPTMA using SCGMAP, see SPCSI),
    !  then divide it by RSTRET**2.
  ENDIF

  ! * Provides Dprim_star_star in ZR1D.
  !   and Dcha_star_star in ZR2D.
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZZSPSVDG(JLEV,JSP)=ZZSPSVDG(JLEV,JSP)+ZR2D(JLEV,JSP)
      ZSVED(JLEV,JSP)=ZSVED(JLEV,JSP)-ZR2D(JLEV,JSP)*ZBDT
      ZSDIV(JLEV,JSP)=ZSDIV(JLEV,JSP)+ZR1D(JLEV,JSP)
      ZR2D(JLEV,JSP)=0.0_JPRB
      ZR1D(JLEV,JSP)=0.0_JPRB
    ENDDO
  ENDDO

  ! * Provides Dprim_star_star in ZSDIV.
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)+ZSDIV(JLEV,JSP)
      ZSDIV(JLEV,JSP)=-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO

  ! * Provides:
  !   a/ - [ gamma [SITR Qcha_rhs - T_rhs] - (Rd SITR)/(SIPR) logprehyd_rhs ]
  !      in array ZSDIV.
  !   b/ (g TRSI)/(H TARSI) LLstar Qcha_rhs in array ZSVED.
  CALL SIDDAD(1,NFLEVG,ZSDIV,ZSVED,ZZSPSPDG,ZZSPTG,ZZSPSPG,ISPCOL)

  !*        2.2  Set up helper arrays for implicit Coriolis case.
                                                                                
  ! IF (LIMPF) THEN
  !   LIMPF not coded in the NH model.
  ! ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       1.    MEMORY TRANSFER.
!              ----------------
                                                                                
IF (LL3D) THEN
  IF (LIMPF) PSPVORG(1:NFLEVG,KSTA:KEND)=ZZSPVORG(1:NFLEVG,KSTA:KEND)
  PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTG  (1:NFLEVG,KSTA:KEND)=ZZSPTG  (1:NFLEVG,KSTA:KEND)
  PSPSPG (         KSTA:KEND)=ZZSPSPG (         KSTA:KEND)
  PSPSPDG(1:NFLEVG,KSTA:KEND)=ZZSPSPDG(1:NFLEVG,KSTA:KEND)
  PSPSVDG(1:NFLEVG,KSTA:KEND)=ZZSPSVDG(1:NFLEVG,KSTA:KEND)
  ! NVDVAR=4 not yet coded.
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSIAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNHSIAD
