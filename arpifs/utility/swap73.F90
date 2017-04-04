SUBROUTINE SWAP73(YDGEOMETRY,YDDIMF,YDSP)

!**** *SWAP73* - ROUTINE TO SWAP SP3 AND SP7 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SWAP73*

!        IMPLICIT ARGUMENTS :  SP7Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY *ECMWF*  (based on SWAP53)
!      ORIGINAL : 91-11-22

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 04-04-30 Aladin only
!      B. Chapnik : 22-mar-06 phase w/ 30R2   
!      M. Jidane  : 05-04-2006 - CY31 Phasing
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : TDIMF
USE YOMSPJB  , ONLY : SPA7
USE YOMCT0   , ONLY : LELAM
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE
TYPE(GEOMETRY)       ,INTENT(INOUT) :: YDGEOMETRY
TYPE(TDIMF)          ,INTENT(INOUT) :: YDDIMF
TYPE(SPECTRAL_FIELD),INTENT(INOUT)  :: YDSP

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZZ(YDGEOMETRY%YRDIM%NSPEC2)

INTEGER(KIND=JPIM) :: J, JLEV, JVAR

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SWAP73',0,ZHOOK_HANDLE)

ASSOCIATE(NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, &
 & NFD2D=>YDDIMF%NFD2D, NS3D=>YDDIMF%NS3D, &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, &
 & NPSP=>YDGEOMETRY%YRMP%NPSP)
!     ------------------------------------------------------------------

!*    1.    COPY SP7Ax INTO SPAx.
!           ---------------------

DO JVAR=1,NS3D
    DO JLEV=1,NFLEVL
      ZZ(:)               =SPA7%SP3D(JLEV,:,JVAR)
      SPA7%SP3D(JLEV,:,JVAR)=YDSP%SP3D(JLEV,:,JVAR)
      YDSP%SP3D(JLEV,:,JVAR) =ZZ(:)
    ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JVAR=1,NFD2D
      ZZ(:)        =SPA7%SP2D(:,JVAR)
      SPA7%SP2D(:,JVAR)=YDSP%SP2D(:,JVAR)
      YDSP%SP2D(:,JVAR)=ZZ(:)
  ENDDO
ENDIF

IF (LELAM) THEN
  DO J=1,2
    DO JLEV=1,NFLEVG
      ZZ(1)           =SPA7%SP1D(JLEV,J)
      SPA7%SP1D(JLEV,J)   =YDSP%SP1D(JLEV,J)
      YDSP%SP1D(JLEV,J)    =ZZ(1)    
    ENDDO
  ENDDO
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SWAP73',1,ZHOOK_HANDLE)

END SUBROUTINE SWAP73
