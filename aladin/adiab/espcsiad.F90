SUBROUTINE ESPCSIAD(&
 ! --- INPUT -----------------------------------------------------------------
 & YDGEOMETRY,YDLAP,YDDYN,YDRIP,YDLEP,KM,KSTA,KEND,LDONEM,&
 ! --- INOUT -----------------------------------------------------------------
 & PSPVORG,PSPDIVG,PSPTG,PSPSPG)

!**** *ESPCSIAD* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN - ADJOINT
!                  SI SCHEME FOR HYDROSTATIC MODEL

! !! The structure of ESPCSIAD must remain very close to SPCSIAD !!
!    The only differences between ESPCSIAD and SPCSIAD are the following ones:
!    * use of YDLEP%RLEPDIM instead of RLAPDI.
!    * use of RLEPINM instead of RLAPIN.
!    * for geometries with significant variations of the mapping factor M,
!      use the ALADIN designed option LESIDG instead of LSIDG.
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
!        K. Yessad (Aug 2009): remove LSITRIC option.
!        K. Yessad (Feb 2012): tests on CDCONF and LL3D in the caller, simplifications.
!        A.Bogatchev 11-04-2013 phsing of cy40, coherence with mdified 
!        modules and renamed nameluists and functions
!        B. Bochenek (Apr 2015): Phasing: move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : MYSETV
USE YOMDYN   , ONLY : TDYN
USE YOMLAP   , ONLY : TLAP
USE YEMLAP   , ONLY : TLEP
USE YOMRIP   , ONLY : TRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
TYPE(TDYN)     ,INTENT(INOUT)       :: YDDYN
TYPE(TRIP)     ,INTENT(INOUT)       :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KM
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
LOGICAL           ,INTENT(IN)    :: LDONEM
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVORG(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(KSTA:KEND)
TYPE(TLAP)    ,INTENT(IN)    :: YDLAP
TYPE(TLEP)    ,INTENT(IN)    :: YDLEP

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZHELP(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)
REAL(KIND=JPRB) :: ZSDIVP(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSPDIVP(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
                                                                                
INTEGER(KIND=JPIM) :: IM, IN, IOFF, ISP, ISPCOL, JLEV, JSP
                                                                                
REAL(KIND=JPRB) :: ZBDT, ZBDT2
                                                                                
LOGICAL :: LLESIDG
                                                                                
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "abor1.intfb.h"
#include "sigamad.intfb.h"
#include "sitnuad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSIAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE( &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NPTRSV=>YDMP%NPTRSV, NPTRSVF=>YDMP%NPTRSVF, &
 & RSTRET=>YDGEM%RSTRET, &
 & SIMO=>YDDYN%SIMO, SIMI=>YDDYN%SIMI, SIVP=>YDDYN%SIVP, TDT=>YDRIP%TDT, &
 & RBTS2=>YDDYN%RBTS2, LIMPF=>YDDYN%LIMPF)
!     ------------------------------------------------------------------

! future LESIDG: like LSIDG but for ALADIN in the case where:
!  - large domain where the variations of the mapping factor M are large.
!  - type of projections where M is quasi constant on a latitude and
!    M can be written as a low order polynomial of mu=sin(latitude).
LLESIDG=.FALSE.

IF (LIMPF) CALL ABOR1(' ESPCSIAD: LIMPF=T not yet available in ALADIN')

!     ------------------------------------------------------------------

!*       3.    MEMORY TRANSFER.
!              ----------------

!     ------------------------------------------------------------------
                                                                                
!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------
                                                                                
!*        2.1  Preliminary initialisations.
                                                                                
IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF
ISPCOL=KEND-KSTA+1
                                                                                
ZBDT=RBTS2*TDT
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

DO JSP=KSTA,KEND
  ZSP(JSP)=ZSP(JSP)-ZBDT*PSPSPG(JSP)
ENDDO
DO JSP=KSTA,KEND
  DO JLEV=1,NFLEVG
    ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*PSPTG(JLEV,JSP)
  ENDDO
ENDDO

!*        2.4  Solve Helmholtz equation

!       If LESIDG, adjoint of:
!         (GM**2 * DIVprim(t+dt)) --> [ tau * (GM**2 * DIVprim(t+dt)) ]
!                                 and [  nu * (GM**2 * DIVprim(t+dt)) ]
!       or if not LESIDG, adjoint of:
!         (GMBAR**2 * DIVprim(t+dt)) --> [ tau * (GMBAR**2 * DIVprim(t+dt)) ]
!                                    and [  nu * (GMBAR**2 * DIVprim(t+dt)) ]
!         where GMBAR=max(M)
                                                                                
CALL SITNUAD(YDGEOMETRY,YDDYN,1,NFLEVG,ZHELP,ZST,ZSP,ISPCOL)

IF (LLESIDG) THEN
  ! LESIDG not yet coded.
  ! Adjoint of the following operations:
  ! - set zsdivpl and zspdivpl to zero.
  ! - memory transfer zzspdivg -> zsdivpl
  ! - call to MXPTMA: zspdivpl=(M**2)*zsdivpl
  ! - zhelp=zsdivpl
ELSE
                                                                                
  !       PSPDIVG=(DIVprim(t+dt)) --> ZHELP=(GMBAR**2 * DIVprim(t+dt)) .
  !       where GMBAR=max(M)
                                                                                
  DO JSP=KSTA,KEND
    DO JLEV=1,NFLEVG
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)+ZHELP(JLEV,JSP)*RSTRET*RSTRET
    ENDDO
  ENDDO
                                                                                
ENDIF

!        Vertical eigenmodes space --> current space.

CALL MXMAOP(SIMO,NFLEVG,1,PSPDIVG(:,KSTA:KEND),1,NFLEVG,ZSPDIVP,1,NFLEVG,&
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
!cdir nodep
      DO JSP=KSTA,KEND
        IN=YDLAP%NVALUE(JSP+IOFF)
        IM=YDLEP%MVALUE(JSP+IOFF)
        ISP=YDLEP%NPME(IM)+IN
        ZSDIVP(JLEV,JSP)=ZSPDIVP(JLEV,JSP)&
         & /(1.0_JPRB-ZBDT2*SIVP(JLEV)*YDLEP%RLEPDIM(ISP))
      ENDDO
    ENDDO
  ENDIF
ENDIF

!        Current space --> vertical eigenmodes space.

CALL MXMAOP(SIMI,NFLEVG,1,ZSDIVP,1,NFLEVG,ZSDIV,1,NFLEVG,&
 & NFLEVG,NFLEVG,ISPCOL)

!*        2.3  Computes right-hand side of Helmholtz equation.

! some LIMPF=T code here: LIMPF=T not yet coded in ALADIN.

IF (LLESIDG) THEN
  ! LESIDG not yet coded.
  ! Adjoint of the following operations:
  !  km such as "n always >0": zsdiv=rlepinm*zzspdivg-zbdt*zsdiv
  !  km such as "n can be 0": zsdiv=zzspdivg-zbdt*rlepdim*zsdiv
ELSE

  DO JSP=KSTA,KEND
    DO JLEV=1,NFLEVG
      IN=YDLAP%NVALUE(JSP+IOFF)
      IM=YDLEP%MVALUE(JSP+IOFF)
      ISP=YDLEP%NPME(IM)+IN
      PSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)
      ZSDIV(JLEV,JSP)=-ZBDT*YDLEP%RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO

ENDIF

CALL SIGAMAD(YDGEOMETRY,YDDYN,1,NFLEVG,ZSDIV,PSPTG(:,KSTA:KEND),PSPSPG(KSTA:KEND),ISPCOL,NFLEVG)

!*        2.2  Set up helper arrays for implicit Coriolis case.
                                                                                
! LIMPF=T not yet coded in ALADIN.

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPCSIAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCSIAD
