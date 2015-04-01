SUBROUTINE SPECRTGES(KDIR,PSP7Q,PSP7I,PSP7L,PGP7Q,PGP7I,PGP7L)

!**** *SPECRTGES* - Computes spectral coeffs of 'TV' (TV defined as RT/Rd) or
!                   spectral coeffs of T from TV and Q

!     Purpose.
!     --------
!           COMPUTES SPECTRAL COEFFICIENTS OF 'TV' (i.e., RT/Rd) or T

!**   Interface.
!     ----------
!        *CALL* *SPECRTGES(...)

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Clive Temperton  *ECMWF*
!      Original : 94-05-16

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 04-02-06: Y. Seity : new arguments to GPRCP
!      M.Hamrud   15-Jan-2006  Revised GPRCP
!      Y.Tremolet 28-Apr-2014  Split for SPECRT
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSPJB  , ONLY : SPA7
USE YOMGEM   , ONLY : YRGEM
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMMP    , ONLY : YRMP
USE YOMCST   , ONLY : RD
USE YOMLUN   , ONLY : NULOUT
USE SPECTRAL_FIELDS_MOD, ONLY: SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIR 
REAL(KIND=JPRB), INTENT(IN)  :: PSP7Q(:,:)
REAL(KIND=JPRB), INTENT(IN)  :: PSP7I(:,:)
REAL(KIND=JPRB), INTENT(IN)  :: PSP7L(:,:)
REAL(KIND=JPRB), INTENT(IN)  :: PGP7Q(:,:,:)
REAL(KIND=JPRB), INTENT(IN)  :: PGP7I(:,:,:)
REAL(KIND=JPRB), INTENT(IN)  :: PGP7L(:,:,:)

!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZT(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZR(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGFL7Q(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZGFL7I(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZGFL7L(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS)

INTEGER(KIND=JPIM) :: IEND, IST, JKGLO, JL, JLEV, IBL  

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "inv_trans.h"
#include "dir_trans.h"
#include "gprcp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPECRTGES',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, NRESOL=>YRDIM%NRESOL, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NBSETLEV=>YRMP%NBSETLEV)

!     ------------------------------------------------------------------


!*       1.    COMPUTES SPECTRAL COEFFS OF 'TV' OR T
!              -------------------------------------

CALL GSTATS(25,0)

CALL INV_TRANS(PSPSCALAR=SPA7%T,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,PGP=ZT)

IF(UBOUND(PSP7Q,2)==NSPEC2) THEN
  CALL INV_TRANS(PSPSCALAR=PSP7Q,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
   & PGP=ZGFL7Q)
  write(nulout,*) 'background T-->Tv: Q taken from spectral'
ELSEIF (UBOUND(PGP7Q,1)==NPROMA.AND. &
   & UBOUND(PGP7Q,2)==NFLEVG.AND.UBOUND(PGP7Q,3)==NGPBLKS) THEN
  ZGFL7Q(:,:,:)=PGP7Q(:,:,:)
  write(nulout,*) 'background T-->Tv: Q taken from gridpoint'
ELSE
  ZGFL7Q(:,:,:)=0.0_JPRB  
  write(nulout,*) 'background T-->Tv: Q is assumed to be zero'
ENDIF

IF(UBOUND(PSP7L,2)==NSPEC2) THEN
  CALL INV_TRANS(PSPSCALAR=PSP7L,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
   & PGP=ZGFL7L)
  write(nulout,*) 'background T-->Tv: L taken from spectral'
ELSEIF (UBOUND(PGP7L,1)==NPROMA.AND. &
   & UBOUND(PGP7L,2)==NFLEVG.AND.UBOUND(PGP7L,3)==NGPBLKS) THEN
  ZGFL7L(:,:,:)=PGP7L(:,:,:)
  write(nulout,*) 'background T-->Tv: L taken from gridpoint'
ELSE
  ZGFL7L(:,:,:)=0.0_JPRB
  write(nulout,*) 'background T-->Tv: L is assumed to be zero'
ENDIF

IF(UBOUND(PSP7I,2)==NSPEC2) THEN
  CALL INV_TRANS(PSPSCALAR=PSP7I,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
   & PGP=ZGFL7I)
  write(nulout,*) 'background T-->Tv: I taken from spectral'
ELSEIF (UBOUND(PGP7I,1)==NPROMA.AND. &
   & UBOUND(PGP7I,2)==NFLEVG.AND.UBOUND(PGP7I,3)==NGPBLKS) THEN
  ZGFL7I(:,:,:)=PGP7I(:,:,:)
  write(nulout,*) 'background T-->Tv: I taken from gridpoint'
ELSE
  ZGFL7I(:,:,:)=0.0_JPRB
  write(nulout,*) 'background T-->Tv: I is assumed to be zero'
ENDIF

CALL GSTATS(1038,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP&PRIVATE(JKGLO,IST,IEND,JLEV,JL,IBL,ZR)
DO JKGLO=1,NGPTOT,NPROMA
  IST =1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  CALL GPRCP(NPROMA,IST,IEND,NFLEVG,&
    & PQ=ZGFL7Q(1,1,IBL),PQI=ZGFL7I(1,1,IBL),PQL=ZGFL7L(1,1,IBL),PR=ZR)

  IF (KDIR == 0) THEN
    DO JLEV=1,NFLEVG
      DO JL=IST,IEND
        ZT(JL,JLEV,IBL)=ZR(JL,JLEV)*ZT(JL,JLEV,IBL)/RD
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JL=IST,IEND
        ZT(JL,JLEV,IBL)=RD*ZT(JL,JLEV,IBL)/ZR(JL,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1038,1)

CALL DIR_TRANS(PSPSCALAR=SPA7%T,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,PGP=ZT)

CALL GSTATS(25,1)
!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPECRTGES',1,ZHOOK_HANDLE)
END SUBROUTINE SPECRTGES
