SUBROUTINE ESPCSIAD(&
 ! --- INPUT -----------------------------------------------------------------
 & CDCONF,KM,KSTA,KEND,LDONEM,&
 ! --- INOUT -----------------------------------------------------------------
 & PSPVORG,PSPDIVG,PSPTG,PSPSPG)

!**** *ESPCSIAD* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN - ADJOINT
!                  SI SCHEME FOR HYDROSTATIC MODEL

! !! The structure of ESPCSIAD must remain very close to SPCSIAD !!
!    The only differences between ESPCSIAD and SPCSIAD are the following ones:
!    * use of RLEPDIM instead of RLAPDI.
!    * use of RLEPINM instead of RLAPIN.
!    * for geometries with significant variations of the mapping factor M,
!      use the ALADIN designed option LESIDG instead of LSIDG.
!    * LSITRIC currently not coded, but probably easily adaptable to ALADIN.
!    * LIMPF currently not coded; this option has probably a sense for LAM
!      domains where the zonal coordinate exactly follows geographic latitudes,
!      and only in this case.

!    The adjoint code for "LVERFLT=T" is not coded.

!     Purpose.
!     --------
!       Compute the adjoint of the celebrated spectral part of the equations:
!        semi-implicit correction for hydrostatic model

!**   Interface.
!     ----------
!        *CALL* *ESPCSIAD(...)

!        Explicit arguments :
!        --------------------
!         INPUT:
!          CDCONF    - configuration of work (see doc.)
!          KM        - Zonal wavenumber
!          KSTA      - first column processed
!          KEND      - last column processed
!          LDONEM    - T if only one m if processed
                                                                                
!         INOUT:
!          PSPVORG   - Vorticity columns
!          PSPDIVG   - divergence columns
!          PSPTG     - temperature columns
!          PSPSPG    - surface pressure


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
!        Karim YESSAD (Feb 2005, moving the hydrostatic SI part in ESPCSIAD)

!     Modifications.
!     --------------
!        K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF
USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LSITRIC
USE YOMDYN   , ONLY : SIMO     ,SIMI     ,SIVP     ,&
 & TDT      ,BETADT   ,VESL     ,&
 & XIDT     ,LIMPF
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

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZZSPVORG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPDIVG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPTG  (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSPG (       KSTA:KEND)
                                                                                
REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZHELP(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)
REAL(KIND=JPRB) :: ZSDIVP(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSPDIVP(NFLEVG,KSTA:KEND)
                                                                                
INTEGER(KIND=JPIM) :: IM, IN, IOFF, ISP, ISPCOL, JLEV, JSP
                                                                                
REAL(KIND=JPRB) :: ZBDT, ZBDT2
                                                                                
LOGICAL :: LL3D,LLDOSI,LLESIDG
                                                                                
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "mxmaop.intfb.h"
#include "sigamad.intfb.h"
#include "sitnuad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSIAD',0,ZHOOK_HANDLE)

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

IF (LIMPF) CALL ABOR1(' ESPCSIAD: LIMPF=T not yet available in ALADIN')
IF (LSITRIC) CALL ABOR1(' ESPCSIAD: LSITRIC=T not yet available in ALADIN')

!     ------------------------------------------------------------------

!*       3.    MEMORY TRANSFER.
!              ----------------

IF (LL3D) THEN
  IF (LIMPF) ZZSPVORG(1:NFLEVG,KSTA:KEND)=PSPVORG(1:NFLEVG,KSTA:KEND)
  ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
  ZZSPTG  (1:NFLEVG,KSTA:KEND)=PSPTG  (1:NFLEVG,KSTA:KEND)
  ZZSPSPG (         KSTA:KEND)=PSPSPG (         KSTA:KEND)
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

  ZHELP = 0.0_JPRB
  ZST   = 0.0_JPRB
  ZSP   = 0.0_JPRB
  ZSDIV = 0.0_JPRB

  ! Set up helper arrays for implicit Coriolis case
  IF (LIMPF) THEN
    ! LIMPF=T not yet coded in ALADIN.
  ENDIF

  !*       2.6  Increment vorticity
                                                                                
  ! LIMPF=T not yet coded in ALADIN.

  !*       2.5  Increment Temperature and surface pressure

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*ZZSPTG(JLEV,JSP)
    ENDDO
  ENDDO
  #ifdef SX4
!cdir nodep
  #endif
  DO JSP=KSTA,KEND
    ZSP(JSP)=ZSP(JSP)-ZBDT*ZZSPSPG(JSP)
  ENDDO

  !*        2.4  Solve Helmholtz equation

  !       If LESIDG, adjoint of:
  !         (GM**2 * DIVprim(t+dt)) --> [ tau * (GM**2 * DIVprim(t+dt)) ]
  !                                 and [  nu * (GM**2 * DIVprim(t+dt)) ]
  !       or if not LESIDG, adjoint of:
  !         (GMBAR**2 * DIVprim(t+dt)) --> [ tau * (GMBAR**2 * DIVprim(t+dt)) ]
  !                                    and [  nu * (GMBAR**2 * DIVprim(t+dt)) ]
  !         where GMBAR=max(M)
                                                                                
  CALL SITNUAD(1,NFLEVG,ZHELP,ZST,ZSP,ISPCOL)

  IF (LLESIDG) THEN
    ! LESIDG not yet coded.
    ! Adjoint of the following operations:
    ! - set zsdivpl and zspdivpl to zero.
    ! - memory transfer zzspdivg -> zsdivpl
    ! - call to MXPTMA: zspdivpl=(M**2)*zsdivpl
    ! - zhelp=zsdivpl
  ELSE
                                                                                
    !       ZZSPDIVG=(DIVprim(t+dt)) --> ZHELP=(GMBAR**2 * DIVprim(t+dt)) .
    !       where GMBAR=max(M)
                                                                                
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)+ZHELP(JLEV,JSP)*RSTRET*RSTRET
      ENDDO
    ENDDO
                                                                                
  ENDIF

  IF (LSITRIC) THEN
    ! LSITRIC not yet coded in ALADIN.
  ELSE

    !        Vertical eigenmodes space --> current space.

    CALL MXMAOP(SIMO,NFLEVG,1,ZZSPDIVG,1,NFLEVG,ZSPDIVP,1,NFLEVG,&
     & NFLEVG,NFLEVG,ISPCOL)

    IF (LLESIDG) THEN
      ! LESIDG not yet coded.
      ! Adjoint of the following operations:
      ! - memory transfer zsdivp -> zsdivpl
      ! - km such as "n always >0": call to MXTURS, result in zspdivpl
      ! - km such as "n can be 0": two calls to MXTURE, result in zspdivpl
      ! - memory transfer zspdivpl -> zspdivp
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

    !        Current space --> vertical eigenmodes space.

    CALL MXMAOP(SIMI,NFLEVG,1,ZSDIVP,1,NFLEVG,ZSDIV,1,NFLEVG,&
     & NFLEVG,NFLEVG,ISPCOL)
  ENDIF

  !*        2.3  Computes right-hand side of Helmholtz equation.

  ! some LIMPF=T code here: LIMPF=T not yet coded in ALADIN.

  IF (LLESIDG) THEN
    ! LESIDG not yet coded.
    ! Adjoint of the following operations:
    !  km such as "n always >0": zsdiv=rlepinm*zzspdivg-zbdt*zsdiv
    !  km such as "n can be 0": zsdiv=zzspdivg-zbdt*rlepdim*zsdiv
  ELSE

    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        ZZSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)
        ZSDIV(JLEV,JSP)=-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
      ENDDO
    ENDDO

  ENDIF

  CALL SIGAMAD(1,NFLEVG,ZSDIV,ZZSPTG,ZZSPSPG,ISPCOL)

  !*        2.2  Set up helper arrays for implicit Coriolis case.
                                                                                
  ! LIMPF=T not yet coded in ALADIN.

ENDIF

!     ------------------------------------------------------------------
                                                                                
!*       1.    MEMORY TRANSFER.
!              ----------------
                                                                                
IF (LL3D) THEN
  IF (LIMPF) PSPVORG(1:NFLEVG,KSTA:KEND)=ZZSPVORG(1:NFLEVG,KSTA:KEND)
  PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTG  (1:NFLEVG,KSTA:KEND)=ZZSPTG  (1:NFLEVG,KSTA:KEND)
  PSPSPG (         KSTA:KEND)=ZZSPSPG (         KSTA:KEND)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSIAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCSIAD
