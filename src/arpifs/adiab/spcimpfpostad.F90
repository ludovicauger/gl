SUBROUTINE SPCIMPFPOSTAD(YDGEOMETRY,YDRIP,YDDYN,KM,KSTA,KEND,PSPVOR,PSPDIV)

!**** *SPCIMPFPOSTAD* - INCREMENT VORTICITY FOR IMPLICIT CORIOLIS CASE - ADJOINT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCIMPFINITAD(..)

!        Explicit arguments :
!        --------------------  KM     - Zonal wavenumber 
!                              KSTA   - First column processed
!                              KEND   - Last columns processed
!                              PSPDIV - Distributed divergence
!                              PSPVOR - Distributed vorticity
!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Tomas Wilhelmsson *ECMWF*
!        30-09-2009 Original with code extracted from spcsiad.F90

!     Modifications.
!     --------------
!       K. Yessad (Feb 2012): tests on LLDOSI in the caller; simplifications.
!       K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCST       , ONLY : ROMEGA
USE YOMDYN       , ONLY : TDYN
USE YOMRIP       , ONLY : TRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
TYPE(TRIP)        ,INTENT(IN)    :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIV(:,:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZALPHA(0:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZDENIM(0:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZEPSI(0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZFPLUS(-1:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZFMINUS(0:YDGEOMETRY%YRDIM%NSMAX+2)

INTEGER(KIND=JPIM) :: ILO, IN, JLEV, JN, IMSP, IRSP, JL  

REAL(KIND=JPRB) :: ZAL, ZBDT, ZEM, ZEN, ZF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPCIMPFPOSTAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & RBTS2=>YDDYN%RBTS2, &
 & TDT=>YDRIP%TDT)
!     ------------------------------------------------------------------

!*       1.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

!*        1.1  Preliminary initialisations.

ZBDT=RBTS2*TDT

!            Set up helper arrays for implicit Coriolis case

ZEM=REAL(KM,JPRB)
ZAL=2.0_JPRB*ZBDT*ROMEGA*ZEM
ILO=KM
IF (KM == 0) THEN
  ZALPHA(0)=0.0_JPRB
  ZDENIM(0)=0.0_JPRB
  ZEPSI(0)=0.0_JPRB
  ILO=1
ENDIF
DO JL=ILO,NSMAX
  ZEN=REAL(JL,JPRB)
  ! !!! N.B. ZALPHA is set up with the negative of the value used in
  !     SPCSI, in order to simplify the manipulations with complex numbers
  ZALPHA(JL)=-ZAL/(ZEN*(ZEN+1.0_JPRB))
  ZDENIM(JL)=1.0_JPRB/(1.0_JPRB+ZALPHA(JL)**2)
  ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0_JPRB*ZEN*ZEN-1.0_JPRB))
ENDDO
ZALPHA(NSMAX+1)=0.0_JPRB
ZDENIM(NSMAX+1)=0.0_JPRB

IF (KM == 0) THEN
  ZFPLUS(0)=0.0_JPRB
  ZFMINUS(0)=0.0_JPRB
ENDIF
ZF=2.0_JPRB*ZBDT*ROMEGA
DO JL=ILO,NSMAX-1
  ZEN=REAL(JL,JPRB)
  ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+1.0_JPRB)
  ZFMINUS(JL)=ZF*(ZEN+1.0_JPRB)*ZEPSI(JL)/ZEN
ENDDO
ZEN=REAL(NSMAX,JPRB)
ZFPLUS(NSMAX)=0.0_JPRB
ZFMINUS(NSMAX)=ZF*(ZEN+1.0_JPRB)*ZEPSI(NSMAX)/ZEN
ZFPLUS(NSMAX+1)=0.0_JPRB
ZFMINUS(NSMAX+1)=0.0_JPRB
ZFMINUS(NSMAX+2)=0.0_JPRB
  
!*       1.5  Increment vorticity

IF (KM == 0) THEN
  DO JN=2,NSMAX
    DO JLEV=1,NFLEVL
      IRSP=KSTA+(JN-KM)*2
      PSPDIV(JLEV,IRSP-2)=PSPDIV(JLEV,IRSP-2)&
        & -ZDENIM(JN)*ZFMINUS(JN)*PSPVOR(JLEV,IRSP)  
    ENDDO
  ENDDO
  DO JN=1,NSMAX-1
    DO JLEV=1,NFLEVL
      IRSP=KSTA+(JN-KM)*2
      PSPDIV(JLEV,IRSP+2)=PSPDIV(JLEV,IRSP+2)&
        & -ZDENIM(JN)*ZFPLUS(JN)*PSPVOR(JLEV,IRSP)  
    ENDDO
  ENDDO
ELSE
  DO JN=KM+1,NSMAX
    DO JLEV=1,NFLEVL
      IRSP=KSTA+(JN-KM)*2
      IMSP=IRSP+1
      PSPDIV(JLEV,IRSP-2)=PSPDIV(JLEV,IRSP-2)&
        & -ZDENIM(JN)*ZFMINUS(JN)*(PSPVOR(JLEV,IRSP)&
        & -ZALPHA(JN)*PSPVOR(JLEV,IMSP))  
      PSPDIV(JLEV,IMSP-2)=PSPDIV(JLEV,IMSP-2)&
        & -ZDENIM(JN)*ZFMINUS(JN)*(PSPVOR(JLEV,IMSP)&
        & +ZALPHA(JN)*PSPVOR(JLEV,IRSP))  
    ENDDO
  ENDDO
  DO JN=KM,NSMAX-1
    DO JLEV=1,NFLEVL
      IRSP=KSTA+(JN-KM)*2
      IMSP=IRSP+1
      PSPDIV(JLEV,IRSP+2)=PSPDIV(JLEV,IRSP+2)&
        & -ZDENIM(JN)*ZFPLUS(JN)*(PSPVOR(JLEV,IRSP)&
        & -ZALPHA(JN)*PSPVOR(JLEV,IMSP))  
      PSPDIV(JLEV,IMSP+2)=PSPDIV(JLEV,IMSP+2)&
        & -ZDENIM(JN)*ZFPLUS(JN)*(PSPVOR(JLEV,IMSP)&
        & +ZALPHA(JN)*PSPVOR(JLEV,IRSP))  
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPCIMPFPOSTAD',1,ZHOOK_HANDLE)
END SUBROUTINE SPCIMPFPOSTAD
