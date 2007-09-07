!OPTIONS XOPT(NOEVAL)
!-----------------------------------------------------------------
SUBROUTINE ACVPPKF( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
 !-----------------------------------------------------------------
 ! - INPUT  2D .
 & PAPRSF, PAPHIF, PDELP, PR, PT, PQ,&
 & PQL   , PQI   , PU  , PV , PVERVEL, PCP,&
 ! - INPUT  1D .
 & PTAUX , PCPS  , PTS ,&
 ! - OUTPUT 2D .
 & PDIFCQ, PDIFCS, PFCCQL, PFCCQN,&
 & KNLAB ,PQCVPP,&
 ! - OUTPUT 1D .
 & KNND , &
 ! - LOCK ARGUMENTS .
 & CDLOCK )  

!-----------------------------------------------------------------

!  Authors  : E. Bazile and P. Bechtold  (CNRM/GMAP et L.A.)
!  04/1998    adapted for ARPEGE from the Meso-NH model
!  05/2002    phased with CONVECTION call for IFS/ECMWF 
!            (routine cucalln.F90 calling both Tiedtke convection scheme 
!             and present scheme)
!             ouput of present scheme (updraft QL and QV) provides also
!             necessary parameters for Tiedtke prognostic cloud scheme

!-----------------------------------------------------------------

!  Modified : 
!  03/2002  P. Marquet.  new  ZFHMLTS, ZFHEVPP in CPFHPRS (for Lopez)
!  03/2002  P. Marquet.  new  LKFDEEP, LKFSHAL
!  03/2002  P. Marquet.  "call deep_convection" 
!                      > "call convection" (deep + shallow)
!  09/2006  E. Bazile : Appel de la routine de shallow convection d'AROME
!                       uniquement

!  Peter.Bechtold@ecmwf.int

! Sequence de  routines :
! aplpar > acvppkf > convection_shal

! iv)  Momentum transport:
!      Option LLUVTRANS: c'est possible d'utiliser maintenant
!           mais pas encore bien teste. Donc par defaut mettre
!           LLUVTRANS=.FALSE.

! vi)   Traceurs passifs - chimie: 
!      Cette partie est utilisee uniquement dans MOCAGE et dans MESONH
!      Si on ne veut pas de transport de traceurs (ex. Ozone,CO) dans 
!      ARPEGE/ECMWF IFS, mettre tout siplement OCHTRANS=FALSE et KCH1=0 
!      (nombre de traceurs). PCH1 (traceur) et PCH1TEN (tendance 
!      convective du traceur) ont alors les dimensions
!      (KLON,KLEV,KCH1=0) qui ne prennent pas de place.

!-----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST  , ONLY :  RG       ,RV       ,&
 & RCPV     ,RETV     ,RCW      ,RCS      ,RLVTT    ,&
 & RLSTT    ,RTT      ,RALPW    ,RBETW    ,RGAMW    ,&
 & RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,&
 & RGAMD  
USE YOMPHY2  , ONLY : TSPHY
USE YOMPHY   , ONLY : LCONDWT, LCVDD 
USE YOMPHY0  , ONLY : RTKFBCVPP
USE YOMCVMNH, ONLY : LSETTADJ, OTADJS,& 
 & XA25, XCRAD, XCDEPTH, XCDEPTH_D, XDTPERT, XENTR, &
 & XZLCL, XZPBL, XWTRIG, XNHGAM, XTFRZ1, XTFRZ2, XSTABT, XSTABC

IMPLICIT NONE

!-----------------------------------------------------------------

INTEGER(KIND=JPIM) ,INTENT(IN)   :: KLON
INTEGER(KIND=JPIM) ,INTENT(IN)   :: KLEV
INTEGER(KIND=JPIM) ,INTENT(IN)   :: KIDIA 
INTEGER(KIND=JPIM) ,INTENT(IN)   :: KFDIA 
INTEGER(KIND=JPIM) ,INTENT(IN)   :: KTDIA 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PAPRSF(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PAPHIF(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PDELP(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PR(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PT(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PQ(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PQL(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PQI(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PU(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PV(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PVERVEL(KLON,KLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PCP(KLON,KLEV)
REAL(KIND=JPRB)    ,INTENT(IN)   :: PTAUX(KLON) 
REAL(KIND=JPRB)    ,INTENT(IN)   :: PCPS(KLON)
REAL(KIND=JPRB)    ,INTENT(IN)   :: PTS(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIFCQ(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIFCS(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFCCQL(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFCCQN(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQCVPP(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNLAB(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNND(KLON) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK

INTEGER(KIND=JPIM) :: JLON, JLEV,I1, I2, I3, I_KBDIA, I_KCH1
REAL(KIND=JPRB) ::&
 & Z_PTAB(KLON,KLEV)  
REAL(KIND=JPRB) :: ZW(KLON,KLEV),&
 & ZDTDT(KLON,KLEV),ZDQVDT(KLON,KLEV),&
 & ZDQLDT(KLON,KLEV),ZDQIDT(KLON,KLEV),&
 & ZDUDT(KLON,KLEV),ZDVDT(KLON,KLEV),&
 & ZUMF(KLON,KLEV), &
 & ZUQV(KLON,KLEV),ZUQL(KLON,KLEV)
REAL(KIND=JPRB) :: ZCH1(KLON,KLEV,0),ZCH1TEN(KLON,KLEV,0)

!    TABLEAU POUR CPFHPFS
REAL(KIND=JPRB) :: ZFHPSL (KLON,0:KLEV), ZFHPSN (KLON,0:KLEV),&
 & ZFHPCL (KLON,0:KLEV), ZFHPCN (KLON,0:KLEV),&
 & ZFHSSL (KLON,0:KLEV), ZFHSSN (KLON,0:KLEV),&
 & ZFHSCL (KLON,0:KLEV), ZFHSCN (KLON,0:KLEV),&
 & ZFEPFP (KLON,0:KLEV), ZFHP   (KLON,0:KLEV),&
 & ZFP    (KLON,0:KLEV)  
REAL(KIND=JPRB) :: ZFPLCL (KLON,0:KLEV), ZFPLCN (KLON,0:KLEV)
REAL(KIND=JPRB) :: ZFPLSL (KLON,0:KLEV), ZFPLSN (KLON,0:KLEV),&
 & ZFCSQL (KLON,0:KLEV), ZFCSQN (KLON,0:KLEV)  
REAL(KIND=JPRB) :: ZFHMLTS(KLON,0:KLEV), ZFHEVPP(KLON,0:KLEV)

REAL(KIND=JPRB) :: ZCAPE(KLON)

INTEGER(KIND=JPIM) :: I_KCOUNT(KLON),I_KCLTOP(KLON),I_KCLBAS(KLON)

!     LOCAL : REAL, INTEGER, LOGICAL
REAL(KIND=JPRB)    :: ZDTCONV, ZTADJS 
INTEGER(KIND=JPIM) :: IKICE
LOGICAL   :: LLREFRESH_ALL, LLDOWN
LOGICAL   :: LLUVTRANS,  LLOCHTRANS
LOGICAL   :: LLCONDWT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cpfhpfs.intfb.h"
#include "cphflux.intfb.h"
#include "cphflux2.intfb.h"
#include "convection_shal.h"
#include "fcttrm.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ACVPPKF',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'ACVPPKF') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

LLCONDWT=.FALSE.

! Calcul de W a partir de OMEGA/P
DO JLEV=1,KLEV
  DO JLON=KIDIA,KFDIA
    ZW(JLON,JLEV) = -PVERVEL(JLON,JLEV)/RG&
     & * PR(JLON,JLEV)*PT(JLON,JLEV)  
  ENDDO
  !
  DO JLON=1,KLON
    ZDTDT (JLON,JLEV)=0.0_JPRB
    ZDQVDT(JLON,JLEV)=0.0_JPRB
    ZDQLDT(JLON,JLEV)=0.0_JPRB
    ZDQIDT(JLON,JLEV)=0.0_JPRB
    ZDUDT(JLON,JLEV)=0.0_JPRB
    ZDVDT(JLON,JLEV)=0.0_JPRB
    Z_PTAB  (JLON,JLEV)=0.0_JPRB
!   PFCCQL(JLON,JLEV)=_ZERO_
!   PFCCQN(JLON,JLEV)=_ZERO_
!   PDIFCQ(JLON,JLEV)=_ZERO_
!   PDIFCS(JLON,JLEV)=_ZERO_
    ZUMF  (JLON,JLEV)=0.0_JPRB
    ZUQV  (JLON,JLEV)=0.0_JPRB
    ZUQL  (JLON,JLEV)=0.0_JPRB
    ZFHPSL(JLON,JLEV)=0.0_JPRB
    ZFHPSN(JLON,JLEV)=0.0_JPRB
    ZFHPCL(JLON,JLEV)=0.0_JPRB
    ZFHPCN(JLON,JLEV)=0.0_JPRB
    ZFHSSL(JLON,JLEV)=0.0_JPRB
    ZFHSSN(JLON,JLEV)=0.0_JPRB
    ZFHSCL(JLON,JLEV)=0.0_JPRB
    ZFHSCN(JLON,JLEV)=0.0_JPRB
    ZFEPFP(JLON,JLEV)=0.0_JPRB
    ZFHP  (JLON,JLEV)=0.0_JPRB
    ZFP   (JLON,JLEV)=0.0_JPRB
    ZFPLSL(JLON,JLEV)=0.0_JPRB
    ZFPLCL(JLON,JLEV)=0.0_JPRB
    ZFPLSN(JLON,JLEV)=0.0_JPRB
    ZFPLCN(JLON,JLEV)=0.0_JPRB
    ZFCSQL(JLON,JLEV)=0.0_JPRB
    ZFCSQN(JLON,JLEV)=0.0_JPRB
    ZFHMLTS(JLON,JLEV)=0.0_JPRB
    ZFHEVPP(JLON,JLEV)=0.0_JPRB
  ENDDO
  !
ENDDO

DO JLON=1,KLON
! PFCCQL(JLON,0)=_ZERO_
! PFCCQN(JLON,0)=_ZERO_
! PDIFCQ(JLON,0)=_ZERO_
! PDIFCS(JLON,0)=_ZERO_
  ZFHPSL(JLON,0)=0.0_JPRB
  ZFHPSN(JLON,0)=0.0_JPRB
  ZFHPCL(JLON,0)=0.0_JPRB
  ZFHPCN(JLON,0)=0.0_JPRB
  ZFHSSL(JLON,0)=0.0_JPRB
  ZFHSSN(JLON,0)=0.0_JPRB
  ZFHSCL(JLON,0)=0.0_JPRB
  ZFHSCN(JLON,0)=0.0_JPRB
  ZFEPFP(JLON,0)=0.0_JPRB
  ZFHP  (JLON,0)=0.0_JPRB
  ZFP   (JLON,0)=0.0_JPRB
  ZFPLSL(JLON,0)=0.0_JPRB
  ZFPLCL(JLON,0)=0.0_JPRB
  ZFPLSN(JLON,0)=0.0_JPRB
  ZFPLCN(JLON,0)=0.0_JPRB
  ZFCSQL(JLON,0)=0.0_JPRB
  ZFCSQN(JLON,0)=0.0_JPRB
  ZFHMLTS(JLON,0)=0.0_JPRB
  ZFHEVPP(JLON,0)=0.0_JPRB
  I_KCOUNT(JLON)  = 0
  ZCAPE (JLON)  =0.0_JPRB
ENDDO

I_KBDIA=1
IKICE=1

LLREFRESH_ALL=.TRUE.

LLDOWN=LCVDD

LLUVTRANS=.FALSE. ! not yet well tested but possible to use

ZDTCONV=TSPHY

LLOCHTRANS=.FALSE.
I_KCH1=0

!- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! Arguments de : CONVECTION
! - - - - - - - - - - - - - -

! KLON      ! horizontal dimension
! KLEV      ! vertical dimension
! KIDIA     ! value of the first point in x
! KFDIA     ! value of the last point in x
! KBDIA     ! vertical  computations start at KBDIA (that is at least 1)
! KTDIA     ! vertical computations can belimited to KLEV + 1 - KTDIA (default=1)

! ZDTCONV   ! Interval of time between two calls of the deep convection scheme
! LLREFRESH_ALL ! refresh or not all tendencies  at every call
! LLODOWN   ! take or not convectivedowndrafts into account
! IKICE     ! flag for ice ( 1 = yes , 0 = no ice )

! PQ     ! grid scale water vapor (kg/kg)
! PQL    ! grid scale r_c  (kg/kg)
! PQI    ! grid scale r_i  (kg/kg)
! PU     ! grid scale wind in x (m/s)
! PV     ! grid scale wind in y (m/s)
! ZW     ! grid scale vertical velocity (m/s)

! KCOUNT ! convective counter (recompute tendency or keep it)
! ZDTDT  ! convective temperat. tendency (K/s)
! ZDQVDT ! convective r_v tendency (1/s)
! ZDQLDT ! convective r_c tendency (1/s)

! Diagnostic variables:

! ZUMF   ! updraft mass flux   (kg/s m2)
! ZCAPE  ! CAPE (J/kg)
! KCLTOP ! cloud top level  (number of model level)
! KCLBAS ! cloud base level (number of model level)
!        ! they are given a value of 0 if no convection

! Momentum transport:

! LLUVTRANS ! compute convective tendencies for horizontal wind
! ZDUDT  ! convective tendency for u (m/s^2)
! ZDVDT  ! convective tendency for v (m/s^2)

! Chemical Tracers:

! LLOCHTRANS ! flag to compute convective transport for chemical tracer
! KCH1       ! number of species
! ZCH1       ! grid scale chemical species
! ZCH1TEN    ! chemical convective tendency (1/s)

!WRITE(0,*)' DANS ACVPPKF CALL CONVECTION_SHAL'
CALL  CONVECTION_SHAL( KLON, KLEV, KIDIA, KFDIA, I_KBDIA, KTDIA,&
 & ZDTCONV, LLREFRESH_ALL, LLDOWN, IKICE,&
 & LSETTADJ, OTADJS,&
 & XA25, XCRAD, XCDEPTH, XCDEPTH_D, XDTPERT, XENTR, &
 & XZLCL, XZPBL, XWTRIG, XNHGAM, XTFRZ1, XTFRZ2, XSTABT, XSTABC, &
 & PAPRSF, PAPHIF/RG, &
 & PT, PQ, PQL, PQI, PU, PV, ZW,&
 & I_KCOUNT, ZDTDT, ZDQVDT, ZDQLDT, ZDQIDT,&
 & ZUMF, ZCAPE, I_KCLTOP, I_KCLBAS,&
 & ZUQV, ZUQL,&
 & LLUVTRANS, ZDUDT, ZDVDT,                     &
 & LLOCHTRANS, I_KCH1, ZCH1, ZCH1TEN )
!WRITE(0,*) ' DANS ACVPPKF SORTIE CONVECTION_SHAL'

! Attention default value of KCLTOP,KCLBAS = 1 if no convection
!- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

!     Define fluxes at half-levels

PQCVPP(:,:)=(ZDQLDT(:,:)+ZDQIDT(:,:))*RTKFBCVPP
IF (.NOT.LLCONDWT) THEN
  DO JLEV=1,KLEV
    DO JLON=KIDIA,KFDIA
      ZDQVDT(JLON,JLEV)=ZDQVDT(JLON,JLEV)+ZDQLDT(JLON,JLEV)+ZDQIDT(JLON,JLEV)
      ZDTDT(JLON,JLEV)= ZDTDT(JLON,JLEV) -&
       & FOLH(PT(JLON,JLEV),0.0_JPRB)/PCP(JLON,JLEV)*ZDQLDT(JLON,JLEV)-&
       & FOLH(PT(JLON,JLEV),1.0_JPRB )/PCP(JLON,JLEV)*ZDQIDT(JLON,JLEV)  
      ZDQLDT(JLON,JLEV)=0.0_JPRB
      ZDQIDT(JLON,JLEV)=0.0_JPRB
!      IF (ZDTDT(JLON,JLEV).LT.0.0_JPRB) THEN
!      WRITE(0,*) 'JLON JLEV=',JLON,JLEV,' ZDQVDT=', ZDQVDT(JLON,JLEV), 'ZDTDT=',ZDTDT(JLON,JLEV),' PQCVPP=',PQCVPP(JLON,JLEV)
!      ENDIF
    ENDDO
  ENDDO
ELSE  !  IF (LLCONDWT)
  !
  call cphflux ( KLON , KIDIA , KFDIA , KLEV , TSPHY ,&
   & .false. , .true. ,&
   & ZDQLDT,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB, PDELP,&
   & PFCCQL )  
  !
  call cphflux ( KLON , KIDIA , KFDIA , KLEV , TSPHY ,&
   & .false. , .true. ,&
   & ZDQIDT,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB, PDELP,&
   & PFCCQN )  
  !
ENDIF

DO JLEV=0,KLEV
  DO JLON=KIDIA,KFDIA
    PFCCQL(JLON,JLEV)= ZFPLCL(JLON,JLEV)-PFCCQL(JLON,JLEV)
    PFCCQN(JLON,JLEV)= ZFPLCN(JLON,JLEV)-PFCCQN(JLON,JLEV)
  ENDDO
ENDDO

CALL CPHFLUX ( KLON , KIDIA , KFDIA , KLEV , TSPHY ,&
 & .false. , .true.,&
 & ZDQVDT,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB,Z_PTAB, PDELP,&
 & PDIFCQ )  

DO JLEV=1,KLEV
  DO JLON=KIDIA,KFDIA
    PDIFCQ(JLON,JLEV)= PDIFCQ(JLON,JLEV)&
     & -PFCCQL(JLON,JLEV)&
     & -PFCCQN(JLON,JLEV)  
  ENDDO
ENDDO

CALL CPHFLUX2( KLON , KIDIA , KFDIA , KLEV , TSPHY ,&
 & .true. , .true. ,&
 & ZDTDT , ZDQVDT , ZDQIDT, ZDQLDT , Z_PTAB , Z_PTAB ,&
 & PT , Z_PTAB , Z_PTAB , PCP , PDELP,&
 & PDIFCS )  

CALL CPFHPFS ( KLON  , KIDIA , KFDIA , KLEV  ,&
 & PFCCQL, PFCCQN, ZFCSQL, ZFCSQN,&
 & ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,&
 &  ZFHMLTS,ZFHEVPP,&
 & PCP   , PT    ,&
 & PCPS  , PTS   ,&
 & ZFHSCL, ZFHSCN, ZFHSSL, ZFHSSN,&
 & ZFHPCL, ZFHPCN, ZFHPSL, ZFHPSN,&
 & ZFHP  , ZFP   , ZFEPFP )  

DO JLEV = KTDIA, KLEV
  DO JLON = KIDIA, KFDIA
    PDIFCS(JLON,JLEV) = PDIFCS(JLON,JLEV)-ZFHP(JLON,JLEV)
  ENDDO
ENDDO

! 0 if no CVPP
DO JLON=KIDIA,KFDIA
  DO JLEV=1,KLEV
    I1=SIGN(1, I_KCLTOP(JLON)-JLEV)
    I2=SIGN(1, I_KCLBAS(JLON)-JLEV)
    I3=-I1*I2
    KNLAB(JLON,JLEV)=MAX(0,I3)
  ENDDO
  KNND(JLON)=MIN(1,I_KCOUNT(JLON))
ENDDO

IF (LHOOK) CALL DR_HOOK('ACVPPKF',1,ZHOOK_HANDLE)
END SUBROUTINE ACVPPKF
