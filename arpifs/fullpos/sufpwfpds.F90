SUBROUTINE SUFPWFPDS(YDEPHY,YDPHY,YDFPFIELDS)

! Purpose :
! -------
!   *SUFPWFPDS* : Set Up Weights Full-Pos Descriptors : to initialise
!               control keys for horizontal interpolations.

! Interface :
! ---------

! Externals :
! ---------
!   ABOR1

! Method :
! ------
!   To control allocation and use of subsequent arrays.

! Reference :
! ---------
!   Full-Pos documentation.

! Author :
! ------
!   08-Apr-1994 Ryad El Khatib   *METEO-FRANCE*

! Modifications :
! -------------
!   14-Jun-2001 R. El Khatib LFPLAKE => NFPLAKE
!   01-Oct-2003 M.Hamrud     Cleaning
!   19-May-2005 R. El Khatib Substantial rewrite
!   G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   R. El Khatib 17-Jul-2013 FABEC post-processing
!   P.Marguinaud    01-Oct-2014 Compute indices for PREP fields interpolations
!   R. El Khatib 27-Jul-2016 Move up SLWIDE
! End Modifications
!-----------------------------------------------------------------------------

USE PARKIND1   ,ONLY : JPRB, JPIM
USE YOMHOOK    ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN    , ONLY : NULOUT
USE YOMFPC    , ONLY : NFPINDYN ,NFPINPHY ,NFPLAKE  ,LTRACEFP ,NFPMASK  ,NFPSURFEX
USE TYPE_FPFIELDS, ONLY : TFPFIELDS
USE YOMFPG    , ONLY : LFPOSHOR, LFPOSBUF
USE YOEPHY    , ONLY : TEPHY
USE YOMPHY    , ONLY : TPHY
USE YOMWFPDS  , ONLY : LQUAD    ,LWSTD04  ,LWLAN04  ,LWSEA04  ,LWSFX04  &
                    &           ,LWSTD12  ,LWLAN12  ,LWSEA12            &
                    & ,LWIC     ,NPSLSFX  ,LPSLSFX

IMPLICIT NONE

TYPE(TEPHY)      ,INTENT(INOUT):: YDEPHY
TYPE(TPHY)       ,INTENT(INOUT):: YDPHY
TYPE (TFPFIELDS), INTENT(IN) :: YDFPFIELDS

LOGICAL :: LLSURF, LLSTD00, LLLAN00, LLSEA00
INTEGER (KIND=JPIM) :: IPSL, I1, I2, I3, I4

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPWFPDS',0,ZHOOK_HANDLE)
ASSOCIATE(LMPHYS=>YDPHY%LMPHYS,LEPHYS=>YDEPHY%LEPHYS, &
 & NFP2DF=>YDFPFIELDS%NFP2DF, NFPPHY=>YDFPFIELDS%NFPPHY, NFPCFU=>YDFPFIELDS%NFPCFU, &
 & NFPXFU=>YDFPFIELDS%NFPXFU, NFP3H=>YDFPFIELDS%NFP3H, NFP3S=>YDFPFIELDS%NFP3S, NFP3F=>YDFPFIELDS%NFP3F)
! 1. Surface postprocessing needed
!    -----------------------------

LLSURF = (LMPHYS.OR.LEPHYS) .AND. LFPOSHOR .AND.&
 &       (NFP3H+NFP3S+NFP3F+NFP2DF+NFPPHY+NFPCFU+NFPXFU > 0)


! 2. Weights
!    -------

LLSTD00 = LFPOSBUF .AND. (NFPINPHY ==  0 .OR. NFPINDYN ==  0)
LWSTD04 = LFPOSBUF .AND. (NFPINPHY ==  4 .OR. NFPINDYN ==  4)
LWSTD12 = LFPOSBUF .AND. (NFPINPHY == 12 .OR. NFPINDYN == 12)
LLLAN00 = LFPOSBUF .AND. (NFPMASK >= 1) .AND. (NFPINPHY ==  0) .AND. LLSURF
LWLAN04 = LFPOSBUF .AND. (NFPMASK >= 1) .AND. (NFPINPHY ==  4) .AND. LLSURF
LWLAN12 = LFPOSBUF .AND. (NFPMASK >= 1) .AND. (NFPINPHY == 12) .AND. LLSURF
LLSEA00 = LFPOSBUF .AND. (NFPMASK >= 2) .AND. (NFPINPHY ==  0) .AND. LLSURF
LWSEA04 = LFPOSBUF .AND. (NFPMASK >= 2) .AND. (NFPINPHY ==  4) .AND. LLSURF
LWSEA12 = LFPOSBUF .AND. (NFPMASK >= 2) .AND. (NFPINPHY == 12) .AND. LLSURF

! Special case for nearest point :
! Get one, anyhow (and then the smallest one)
LWSTD04 = LWSTD04 .OR. (LLSTD00 .AND. .NOT.LWSTD12)
LWLAN04 = LWLAN04 .OR. (LLLAN00 .AND. .NOT.LWLAN12)
LWLAN04 = LWLAN04 .OR. (LLSEA00 .AND. .NOT.LWSEA12)
LWSFX04 = NFPSURFEX == 2 

IF (LWSFX04) THEN
  IPSL = 1
  DO I1 = 0, 1
    DO I2 = 0, 1
      DO I3 = 0, 1
        DO I4 = 0, 1
          NPSLSFX(I1, I2, I3, I4) = IPSL
          LPSLSFX(1, IPSL) = I1 > 0
          LPSLSFX(2, IPSL) = I2 > 0
          LPSLSFX(3, IPSL) = I3 > 0
          LPSLSFX(4, IPSL) = I4 > 0
          IPSL = IPSL + 1
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDIF

! 4. Lake/Island index
!    -----------------

LWIC = (NFPLAKE /= 0) .AND. LFPOSHOR
! Computed with quadratic weights, to minimize the number of isolated point
LWLAN12 = LWLAN12 .OR. LWIC
LWSEA12 = LWSEA12 .OR. (LWIC .AND. NFPMASK >= 2)


! 5. Miscellaneous
!    -------------

LQUAD=LWSTD12 .OR. LWLAN12 .OR. LWSEA12 


! 6. Print out
!    ---------

IF(LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='('' MODULE YOMWFPDS'')')
  WRITE(UNIT=NULOUT,FMT='('' LWSTD04 = '',L2,'' LWLAN04 = '',L2,'' LWSEA04 = '',L2,'' LWSFX04 = '',L2)')&
  & LWSTD04, LWLAN04, LWSEA04, LWSFX04
  WRITE(UNIT=NULOUT,FMT='('' LWSTD12 = '',L2,'' LWLAN12 = '',L2,'' LWSEA12 = '',L2)')&
  & LWSTD12, LWLAN12, LWSEA12
  WRITE(UNIT=NULOUT,FMT='('' LQUAD = '',L2,'' LWIC = '',L2)') LQUAD, LWIC
ENDIF


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPWFPDS',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPWFPDS

