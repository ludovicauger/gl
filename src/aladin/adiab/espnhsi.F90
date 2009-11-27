SUBROUTINE ESPNHSI(&
 ! --- INPUT -----------------------------------------------------------------
 & CDCONF,KM,KSTA,KEND,LDONEM, &
 ! --- INOUT -----------------------------------------------------------------
 & PSPVORG,PSPDIVG,PSPTG,PSPSPG,PSPSPDG,PSPSVDG) 

!**** *ESPNHSI* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN

! !! The structure of ESPNHSI must remain very close to SPNHSI !!
!    The only differences between ESPNHSI and SPNHSI are the following ones:
!    * use of RLEPDIM instead of RLAPDI.
!    * use of RLEPINM instead of RLAPIN.
!    * for geometries with significant variations of the mapping factor M,
!      use the ALADIN designed option LESIDG instead of LSIDG.
!    * LIMPF not coded in ALADIN for the time being.

!     Purpose.
!     --------

!     Semi-implicit scheme in the NH model with (Qcha, dver or d4) as
!     NH prognostic variables, in ALADIN.

!     When the constraint C1 is matched, I_NITERHELM=0; if not matched
!     I_NITERHELM>0.
!     The predictor has dver(t+dt) (or d4(t+dt)), D'(t+dt), zeta'(t+dt),
!     Qcha(t+dt), T(t+dt), log(prehyds)(t+dt) as unknown.
!     The corrector steps (JITER>0) work in an incremental manner,
!     the unknowns are (delta X) = X(jiter) - X(iter=0), where
!     X=dver(t+dt), D'(t+dt), etc...
!     The incremental method makes the calculation of the RHS simpler
!     in the corrector steps; this is equivalent to replace:
!      * zeta_star by 0.
!      * Dcha_star_star by 0.
!      * Dprim_star_star by
!        beta**2 (Delta t)**2 vnabla'**2 * C**2 * COR * Mbar**2 D'(t+dt,jiter-1)

!**   Interface.
!     ----------
!        *CALL* *ESPNHSI(...)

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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Sylvie Malardel (original, March 1992)
!        Karim YESSAD (Feb 2005, moving the NH SI scheme part in ESPNHSI)

!     Modifications.
!     --------------
!        K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.
!        K. Yessad Aug-2007: update comments and LIMPF markers according
!            to what is done in SPNHSI.
!        K. Yessad Aug-2007: iterative algorithm to relax the C1 constraint
!        A. Bogatchev Jun-2008: phasing cy34

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD     ,RG
USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LSITRIC
USE YOMDYN   , ONLY : SIMO     ,SIMI     ,SIFACI   ,&
 & SITR     ,SITRA    ,SIVP     ,&
 & TDT      ,BETADT   ,VESL     ,XIDT     ,NITERHELM,&
 & LIMPF    ,LVERFLT  ,REPSVFVO ,REPSVFDI ,NLEVVF   ,NDLNPR
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : RLEPDIM  ,NPME     ,MVALUE
USE YOMGEM   , ONLY : RSTRET
USE YOMCVER  , ONLY : LRNHC1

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

REAL(KIND=JPRB),ALLOCATABLE :: ZZSPGDIVG(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZZSPDIV0G(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZZSPGDIV0G(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZZSPVOR0G(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZZSPSVD0G(:,:)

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
INTEGER(KIND=JPIM) :: I_NITERHELM,JITER

REAL(KIND=JPRB) :: ZBDT, ZBDT2, ZRRT, ZCC, ZBTCM, ZBTCMH, ZCT
                                                                                
LOGICAL :: LL3D,LLDOSI,LLDOVERFLT,LLESIDG
LOGICAL :: LLNH_NOC1

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "mxmaop.h"
END INTERFACE


#include "abor1.intfb.h"
#include "siseve.intfb.h"
#include "si_cccor.intfb.h"
#include "sidd.intfb.h"
#include "sigam.intfb.h"
#include "siptp.intfb.h"
#include "sitnu.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSI',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

LL3D=(NCONF == 1.OR.NCONF == 131.OR.NCONF == 401 &
 & .OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)
LLDOSI=LL3D.AND.(CDCONF == 'A'.OR.CDCONF == 'I'.OR.&
 & CDCONF == 'S' .OR. CDCONF == 'T')
LLDOVERFLT=LL3D.AND.LVERFLT.AND.CDCONF == 'A'

! * Case where the C1 constraint is not matched.
LLNH_NOC1=(.NOT.(NDLNPR == 1)).AND.(.NOT.LRNHC1)
IF (LLNH_NOC1) THEN
  I_NITERHELM=NITERHELM
ELSE
  I_NITERHELM=0
ENDIF

! future LESIDG: like LSIDG but for ALADIN in the case where:
!  - large domain where the variations of the mapping factor M are large.
!  - type of projections where M is quasi constant on a latitude and
!    M can be written as a low order polynomial of mu=sin(latitude).
LLESIDG=.FALSE.

IF (LIMPF) CALL ABOR1(' ESPNHSI: LIMPF=T not yet available in ALADIN')
IF (LSITRIC) CALL ABOR1(' ESPNHSI: LSITRIC=T not yet available in ALADIN')

!     ------------------------------------------------------------------

!*       1.    MEMORY TRANSFER.
!              ----------------

IF (LL3D) THEN
  IF (LIMPF.OR.LVERFLT) ZZSPVORG(1:NFLEVG,KSTA:KEND)=&
   & PSPVORG(1:NFLEVG,KSTA:KEND)
  ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
  ZZSPTG  (1:NFLEVG,KSTA:KEND)=PSPTG  (1:NFLEVG,KSTA:KEND)
  ZZSPSPG (         KSTA:KEND)=PSPSPG (         KSTA:KEND)
  ZZSPSPDG(1:NFLEVG,KSTA:KEND)=PSPSPDG(1:NFLEVG,KSTA:KEND)
  ZZSPSVDG(1:NFLEVG,KSTA:KEND)=PSPSVDG(1:NFLEVG,KSTA:KEND)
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
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*BETADT*(1.0_JPRB+XIDT)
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

  IF (I_NITERHELM > 0) THEN
    ALLOCATE(ZZSPGDIVG(1:NFLEVG,KSTA:KEND))
    ALLOCATE(ZZSPDIV0G(1:NFLEVG,KSTA:KEND))
    ALLOCATE(ZZSPGDIV0G(1:NFLEVG,KSTA:KEND))
    ALLOCATE(ZZSPVOR0G(1:NFLEVG,KSTA:KEND))
    ALLOCATE(ZZSPSVD0G(1:NFLEVG,KSTA:KEND))
  ENDIF

  !*        2.2  Set up helper arrays for implicit Coriolis case.

  ! IF (LIMPF) THEN
  !   LIMPF not coded for ALADIN-NH.
  ! ENDIF

  DO JITER=0,I_NITERHELM

    !*        2.3  Computes right-hand side of Helmholtz equation.

    IF (JITER == 0) THEN

      ! * Provides:
      !   a/ - [ gamma [SITR Qcha_rhs - T_rhs] - (Rd SITR)/(SIPR) logprehyd_rhs ]
      !      in array ZSDIV.
      !   b/ (g TRSI)/(H TARSI) LLstar Qcha_rhs in array ZSVED.
      CALL SIDD(1,NFLEVG,ZSDIV,ZSVED,ZZSPSPDG,ZZSPTG,ZZSPSPG,ISPCOL)

      ! * Provides Dprim_star_star in ZSDIV.
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP+IOFF)
          IM=MVALUE(JSP+IOFF)
          ISP=NPME(IM)+IN
          ZSDIV(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
        ENDDO
      ENDDO

    ELSE

      ! * Compute C**2 * COR * Mbar**2 D'(t+dt,jiter-1)
      CALL SI_CCCOR(1,NFLEVG,ISPCOL,ZZSPGDIVG,ZSDIV)

      ! * Multiply by beta**2 (Delta t)**2 vnabla'**2
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP+IOFF)
          IM=MVALUE(JSP+IOFF)
          ISP=NPME(IM)+IN
          ZSDIV(JLEV,JSP)=ZBDT*ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
        ENDDO
      ENDDO

    ENDIF

    ! * Provides Dprim_star_star_star (in ZSDIV) from Dprim_star_star (in ZSDIV)
    ! IF (LIMPF) THEN
    !   LIMPF not coded for ALADIN-NH.
    ! ENDIF

    ! * Provides Dprim_star_star in ZR1D.
    !   and Dcha_star_star in ZR2D.
    IF (JITER == 0) THEN
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JSP=KSTA,KEND
          ZR2D(JLEV,JSP)=ZZSPSVDG(JLEV,JSP)-ZBDT*ZSVED(JLEV,JSP)
        ENDDO
      ENDDO
    ELSE
      ! Dcha_star_star is replaced by zero.
      ZR2D(1:NFLEVG,KSTA:KEND)=0.0_JPRB
    ENDIF
    ZR1D(1:NFLEVG,KSTA:KEND)=ZSDIV(1:NFLEVG,KSTA:KEND)

    IF (LLESIDG) THEN
      ! LESIDG not yet coded.
      ! Multiply ZR1D by M**2 (CALL MXPTMA using SCGMAP, see SPCSI),
      !  then divide it by RSTRET**2.
    ENDIF

    ! * Provides "LLstar Dprim_star_star" (mult by a constant coefficient)
    !   in ZSRHS.
    CALL SISEVE(1,NFLEVG,ZR1D,ZSRHS,ISPCOL)

    ! * Provides "Tau Dprim_star_star" (mult by a constant coefficient) in ZST.
    CALL SITNU(1,NFLEVG,ZR1D,ZST,ZSP,ISPCOL)

    ! * Provides "LLstar Tau Dprim_star_star" (mult by a constant coefficient)
    !   in ZWORK.
    CALL SISEVE(1,NFLEVG,ZST,ZWORK,ISPCOL)
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JSP=KSTA,KEND
        ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)*RCVD*ZRRT
      ENDDO
    ENDDO

    ! * Provides
    !   "[I - beta**2 (Delta t)**2 C**2 Mbar**2 vnabla'**2] Dcha_star_star"
    !   in ZSVED.
    IF (JITER == 0) THEN
      IF (LLESIDG) THEN
        ! LESIDG not yet coded.
        ! First compute ZR3D=ZR2D*RLEPDIM.
        ! Multiply ZR3D by M**2 (CALL MXPTMA using SCGMAP, see SPCSI),
        !  put the result in a separate array ZR4D.
        ! Compute ZSVED using ZR2D and ZR4D:
        !  ZSVED=ZR2D-(ZBTCM/(RSTRET*RSTRET))*ZR4D.
      ELSE
        DO JLEV=1,NFLEVG
!cdir nodep
          DO JSP=KSTA,KEND
            IN=NVALUE(JSP+IOFF)
            IM=MVALUE(JSP+IOFF)
            ISP=NPME(IM)+IN
            ZSVED(JLEV,JSP)=ZR2D(JLEV,JSP)*(1.0_JPRB-ZBTCM*RLEPDIM(ISP))
          ENDDO
        ENDDO
      ENDIF
    ELSE
      ! ZSVED is simply 0 in this case.
      ZSVED(1:NFLEVG,KSTA:KEND)=0.0_JPRB
    ENDIF

    ! * Provides "SIFAC * RHS of the Helmholtz eqn" in ZSRHS2.
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JSP=KSTA,KEND
        ZSRHS2(JLEV,JSP)=ZBTCMH*(SITR/SITRA)*&
         & (ZSRHS(JLEV,JSP)-ZWORK(JLEV,JSP))+&
         & ZSVED(JLEV,JSP)  
      ENDDO
    ENDDO

    ! * Case LIMPF: add terms containing Dcha_star_star(m,n),
    !   Dcha_star_star(m,n-2), Dcha_star_star(m,n+2) in the RHS.
    ! IF (LIMPF .AND. (JITER == 0)) THEN
    !   LIMPF not coded for ALADIN-NH.
    ! ENDIF

    ! * Multiply by array SIFACI to obtain the RHS of the Helmholtz eqn,
    !   stored in ZSRHS.
    CALL MXMAOP(SIFACI,1,NFLEVG,ZSRHS2,1,NFLEVG,ZSRHS,1,NFLEVG,&
     & NFLEVG,NFLEVG,ISPCOL)

    !*        2.4  Solve Helmholtz equation (compute dver(t+dt))

    IF (LSITRIC) THEN
      ! LSITRIC not yet coded in ALADIN.
    ELSE

      ! Current space --> vertical eigenmodes space
      ! (multiply by matrix Q stored in SIMI).

      CALL MXMAOP(SIMI,1,NFLEVG,ZSRHS,1,NFLEVG,ZSDIVP,1,NFLEVG,&
       & NFLEVG,NFLEVG,ISPCOL)

      ! Inversion of Helmholtz equation itself.

      IF (LLESIDG) THEN
        ! LESIDG not yet coded.
        ! - memory transfer zsdivp -> zsdivpl
        ! - km such as "n always >0": call to MXTURS, result in zspdivpl
        ! - km such as "n can be 0": two calls to MXTURE, result in zspdivpl
        ! - memory transfer zspdivpl -> zzspsvdg
      ELSE

        ! Case designed when no stretching:

        IF (LIMPF) THEN
          ! LIMPF not coded for ALADIN-NH.
        ELSE

          ! Inversion of a diagonal matrix, provides Q*dver(t+dt).
          DO JLEV=1,NFLEVG
!cdir nodep
            DO JSP=KSTA,KEND
              IN=NVALUE(JSP+IOFF)
              IM=MVALUE(JSP+IOFF)
              ISP=NPME(IM)+IN
              ZSPDIVP(JLEV,JSP)=ZSDIVP(JLEV,JSP)&
               & /(1.0_JPRB-ZBDT2*SIVP(JLEV)*RLEPDIM(ISP))
            ENDDO
          ENDDO
        ENDIF
      ENDIF

      ! Vertical eigenmodes space --> current space.
      ! (multiply by matrix Q**(-1) stored in SIMO).
      ! Provides dver(t+dt).
      CALL MXMAOP(SIMO,1,NFLEVG,ZSPDIVP,1,NFLEVG,ZZSPSVDG,1,&
       & NFLEVG,NFLEVG,NFLEVG,ISPCOL)

    ENDIF

    !*        2.5  Recover the other prognostic variables
    !              (successively D, T, "spd" and log(prehyds)).

    DO JSP=KSTA,KEND
      ZSP(JSP) = 0.0_JPRB
    ENDDO

    ! * Provides "Gamma d(t+dt)" in array ZWORK.
    CALL SIGAM(1,NFLEVG,ZWORK,ZZSPSVDG,ZSP,ISPCOL)

    ! * Provides
    !   " beta**2 (Delta t)**2 vnabla'**2 (- SITR Gamma + C**2) d(t+dt)
    !   + Dprim_star_star "
    !   in array ZSRHS.
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        ZSRHS(JLEV,JSP)=(ZZSPSVDG(JLEV,JSP)*RD*ZCC &
         & -ZWORK(JLEV,JSP))*SITR*ZBDT*ZBDT*&
         & RLEPDIM(ISP)+ZR1D(JLEV,JSP)  
      ENDDO
    ENDDO

    ! * Provides D'(t+dt).
    IF (LLESIDG) THEN
      ! LESIDG not yet coded.
      ! Divide by the pentadiagonal operator
      ! [I - beta**2 (Delta t)**2 vnabla'**2 C**2 M**2]
      ! (LU decomposition to be done in SUNHHEG,
      ! calls to MXTURS or MXTURE according to KM to be done).
      ! For the KM where "RLEPDIM" is never 0
      ! it is desirable to work with the symmetric
      ! operator [vnabla'**(-2) - beta**2 (Delta t)**2 C**2 M**2]
      ! after having multiplied the RHS "ZSRHS" by "RLEPINM".
    ELSE

      ! * Retrieve D'(t+dt).

      IF (LIMPF) THEN
        ! LIMPF not coded for ALADIN-NH.
      ELSE
        ! * Division by the diagonal operator
        !   [I - beta**2 (Delta t)**2 vnabla'**2 C**2 RSTRET**2].
        DO JLEV=1,NFLEVG
!cdir nodep
          DO JSP=KSTA,KEND
            IN=NVALUE(JSP+IOFF)
            IM=MVALUE(JSP+IOFF)
            ISP=NPME(IM)+IN
            ZZSPDIVG(JLEV,JSP)=ZSRHS(JLEV,JSP)/(1.0_JPRB-ZBTCM*RLEPDIM(ISP))
          ENDDO
        ENDDO
      ENDIF
    ENDIF

    ! * Provides Mbar**2 D'(t+dt).
    IF (LLESIDG) THEN
      ! LESIDG not yet coded.
      ! Apply a spectral multiplication by M**2
      ! (CALL MXPTMA using SCGMAP, see SPCSI).
    ELSE
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JSP=KSTA,KEND
          ZWORK(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)*RSTRET*RSTRET
        ENDDO
      ENDDO
    ENDIF

    !*       2.6  Increment vorticity for case LIMPF=T

    ! IF (LIMPF) THEN
    !   LIMPF not coded for ALADIN-NH.
    ! ENDIF

    !*       2.7  Savings.

    IF (I_NITERHELM > 0) THEN
      IF (JITER == 0) THEN
        ! Save D'(t+dt,iter=0), Mbar**2 D'(t+dt,iter=0),
        !  zeta'(t+dt,iter=0), dver(t+dt,iter=0).
        ZZSPDIV0G(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
        ZZSPGDIV0G(1:NFLEVG,KSTA:KEND)=ZWORK(1:NFLEVG,KSTA:KEND)
        IF (LIMPF) ZZSPVOR0G(1:NFLEVG,KSTA:KEND)=ZZSPVORG(1:NFLEVG,KSTA:KEND)
        ZZSPSVD0G(1:NFLEVG,KSTA:KEND)=ZZSPSVDG(1:NFLEVG,KSTA:KEND)
      ENDIF

      ! Save Mbar**2 D'(t+dt,jiter) in ZZSPGDIVG
      IF (JITER == 0) THEN
        ZZSPGDIVG(1:NFLEVG,KSTA:KEND)=ZWORK(1:NFLEVG,KSTA:KEND)
      ELSE
        DO JLEV=1,NFLEVG
          DO JSP=KSTA,KEND
            ZZSPGDIVG(JLEV,JSP)=ZWORK(JLEV,JSP)+ZZSPGDIV0G(JLEV,JSP)
          ENDDO
        ENDDO
      ENDIF
    ENDIF

  ENDDO ! End loop on JITER

  !*       2.8  Add the increment and recover X(t+dt)
  !             for X=D',Mbar**2 D',zeta',dver, and deallocate.

  IF (I_NITERHELM > 0) THEN

    DO JLEV=1,NFLEVG
!cdir nodep
      DO JSP=KSTA,KEND
        ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)+ZZSPDIV0G(JLEV,JSP)
        ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)+ZZSPGDIV0G(JLEV,JSP)
        ZZSPSVDG(JLEV,JSP)=ZZSPSVDG(JLEV,JSP)+ZZSPSVD0G(JLEV,JSP)
      ENDDO
    ENDDO
    IF (LIMPF) THEN
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JSP=KSTA,KEND
          ZZSPVORG(JLEV,JSP)=ZZSPVORG(JLEV,JSP)+ZZSPVOR0G(JLEV,JSP)
        ENDDO
      ENDDO
    ENDIF

    DEALLOCATE(ZZSPGDIVG)
    DEALLOCATE(ZZSPDIV0G)
    DEALLOCATE(ZZSPGDIV0G)
    DEALLOCATE(ZZSPVOR0G)
    DEALLOCATE(ZZSPSVD0G)

  ENDIF

  !*       2.9  Increment T, log(prehyds) and spd.

  ! * Provides some intermediate quantities allowing to compute
  !   T(t+dt) (in ZST), log(prehyds)(t+dt) (in ZSP), spd(t+dt) (in ZSNHP).
  CALL SIPTP(1,NFLEVG,ZWORK,ZZSPSVDG,ZSNHP,ZST,ZSP,ISPCOL)

  ! * Provides T(t+dt) (in ZZSPTG) and spd(t+dt) (in ZZSPSPDG).
  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      ZZSPTG(JLEV,JSP)=ZZSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)
      ZZSPSPDG(JLEV,JSP)=ZZSPSPDG(JLEV,JSP)-ZBDT*ZSNHP(JLEV,JSP)
    ENDDO
  ENDDO

  ! * Provides log(prehyds)(t+dt) (in ZZSPSPG).
!cdir nodep
  DO JSP=KSTA,KEND
    ZZSPSPG(JSP)=ZZSPSPG(JSP)-ZBDT*ZSP(JSP)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       3.    MEMORY TRANSFER.
!              ----------------

IF (LL3D) THEN
  IF (LIMPF.OR.LVERFLT) PSPVORG(1:NFLEVG,KSTA:KEND)=&
   & ZZSPVORG(1:NFLEVG,KSTA:KEND)
  PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTG  (1:NFLEVG,KSTA:KEND)=ZZSPTG  (1:NFLEVG,KSTA:KEND)
  PSPSPG (         KSTA:KEND)=ZZSPSPG (         KSTA:KEND)
  PSPSPDG(1:NFLEVG,KSTA:KEND)=ZZSPSPDG(1:NFLEVG,KSTA:KEND)
  PSPSVDG(1:NFLEVG,KSTA:KEND)=ZZSPSVDG(1:NFLEVG,KSTA:KEND)
ENDIF

!     ------------------------------------------------------------------

!*       4.    VERTICAL FILTER.
!              ----------------

! 2-del-eta filter:  eps*f_(i-1) +(1-2*eps)*f_i + eps*f_(i+1)
! on VOR and DIV for levs 1 to NLEVVF

IF (LLDOVERFLT) THEN

  ! K.Y.: filtering also the vertical divergence is questionable.
  ZCT=TDT/(1._JPRB+TDT)
  PSPVORG(1,KSTA:KEND)=  ZZSPVORG(1,KSTA:KEND)&
   & +ZCT*REPSVFVO*(ZZSPVORG(2,KSTA:KEND)-ZZSPVORG(1,KSTA:KEND))
  PSPDIVG(1,KSTA:KEND)=  ZZSPDIVG(1,KSTA:KEND)&
   & +ZCT*REPSVFDI*(ZZSPDIVG(2,KSTA:KEND)-ZZSPDIVG(1,KSTA:KEND))
  DO JLEV=2,NLEVVF
    PSPVORG(JLEV,KSTA:KEND)=  ZZSPVORG(JLEV,KSTA:KEND)&
     & + ZCT*REPSVFVO*(ZZSPVORG(JLEV-1,KSTA:KEND)&
     & -2.0_JPRB*ZZSPVORG(JLEV,KSTA:KEND) &
     & + ZZSPVORG(JLEV+1,KSTA:KEND))
    PSPDIVG(JLEV,KSTA:KEND)=  ZZSPDIVG(JLEV,KSTA:KEND)&
     & + ZCT*REPSVFDI*(ZZSPDIVG(JLEV-1,KSTA:KEND)&
     & -2.0_JPRB*ZZSPDIVG(JLEV,KSTA:KEND) &
     & + ZZSPDIVG(JLEV+1,KSTA:KEND))
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSI',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNHSI
