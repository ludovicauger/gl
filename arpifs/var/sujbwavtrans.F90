SUBROUTINE SUJBWAVTRANS

!**** *SUJBWAVTRANS*  - Initialize the multi-resolution spherical transforms
!*                      for the Wavelet Jb

!     Purpose.
!     --------
!           Initialize multi-resolution spherical transforms for Wavelet Jb
!**   Interface.
!     ----------
!        *CALL* *SUJBWAVTRANS*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mike Fisher   *ECMWF*

!     Modifications.
!     --------------
!        Original : 2001-08-16
!        Modified : 
!     ------------------------------------------------------------------

#include "tsmbkind.h"
#include "hugekind.h"

USE YOMDIM   , ONLY : NDGLG, NSMAX
USE YOMGEM   , ONLY : NLOENG
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : LSPLIT, NAPSETS
USE YOMCT0   , ONLY : NPRGPEW, NPRGPNS, NPRTRW
USE YOMWAVELET,ONLY : N_WAVELET_CUTOFFS,  N_WAVELET_SCALES, NMAX_RESOL, &
                    & GRID_DEFINITION, NSMIN_WAVELET

IMPLICIT NONE

REAL_B, ALLOCATABLE :: ZMU(:)

!     LOCAL SCALARS
INTEGER_M :: JSCALE, IDGL, ISMAX, IGPTOT
REAL_B    :: ZLON, ZLAT

INTERFACE
#include "setup_trans.h"
#include "trans_inq.h"
END INTERFACE

!      -----------------------------------------------------------

IF (N_WAVELET_SCALES > NMAX_RESOL) THEN
  WRITE (NULOUT,*) 'SUJBWAVTRANS: The number of wavelet scales exceeds the'
  WRITE (NULOUT,*) 'maximum number of spherical transform resolutions.'
  WRITE (NULOUT,*) 'NMAX_RESOL=',NMAX_RESOL
  WRITE (NULOUT,*) 'N_WAVELET_SCALES=',N_WAVELET_SCALES
  WRITE (NULOUT,*) 'Increase NMAX_RESOL (in NAMTRANS) and rerun'
  CALL ABOR1 ('SUJBWAVTRANS: N_WAVELET_SCALES > NMAX_RESOL')
ENDIF

ALLOCATE (GRID_DEFINITION(N_WAVELET_SCALES))

!     Set up the grid definition for scale 1 (full model resolution).
!     NB: Full resolution is assumed to have resolution identifier 1.

GRID_DEFINITION(1)%NRESOL_ID = 1

ALLOCATE(GRID_DEFINITION(1)%NSTA(NDGLG+NPRGPNS-1,NPRGPEW))
ALLOCATE(GRID_DEFINITION(1)%NONL(NDGLG+NPRGPNS-1,NPRGPEW))
ALLOCATE(GRID_DEFINITION(1)%NLOENG(NDGLG))
ALLOCATE(GRID_DEFINITION(1)%NPTRFRSTLAT(NPRGPNS))
ALLOCATE(GRID_DEFINITION(1)%NFRSTLAT(NPRGPNS))
ALLOCATE(GRID_DEFINITION(1)%NLSTLAT(NPRGPNS))
ALLOCATE(GRID_DEFINITION(1)%NASM0(0:NSMAX))
ALLOCATE(ZMU(NDGLG))

CALL TRANS_INQ (KRESOL=      GRID_DEFINITION(1)%NRESOL_ID, &
              & KSPEC2=      GRID_DEFINITION(1)%NSPEC2, &
              & KGPTOT=      GRID_DEFINITION(1)%NGPTOT, &
              & KGPTOTG=     GRID_DEFINITION(1)%NGPTOTG, &
              & KGPTOTMX=    GRID_DEFINITION(1)%NGPTOTMX, &
              & KPTRFRSTLAT= GRID_DEFINITION(1)%NPTRFRSTLAT, &
              & KFRSTLAT=    GRID_DEFINITION(1)%NFRSTLAT, &
              & KLSTLAT=     GRID_DEFINITION(1)%NLSTLAT, &
              & KSTA=        GRID_DEFINITION(1)%NSTA, &
              & KONL=        GRID_DEFINITION(1)%NONL, &
              & KPTRFLOFF=   GRID_DEFINITION(1)%NPTRFLOFF, &
              & KNUMP=       GRID_DEFINITION(1)%NUMP, &
              & KASM0=       GRID_DEFINITION(1)%NASM0, &
              & PMU=         ZMU)

ALLOCATE(GRID_DEFINITION(1)%MYMS(GRID_DEFINITION(1)%NUMP))
CALL TRANS_INQ (KRESOL=GRID_DEFINITION(1)%NRESOL_ID, &
              & KMYMS= GRID_DEFINITION(1)%MYMS)

GRID_DEFINITION(1)%NDGLG     = NDGLG
GRID_DEFINITION(1)%NSMAX     = NSMAX
GRID_DEFINITION(1)%NLOENG(:) = NLOENG(1:NDGLG)

IGPTOT = GRID_DEFINITION(1)%NGPTOT
ALLOCATE(GRID_DEFINITION(1)%GELAM(IGPTOT))
ALLOCATE(GRID_DEFINITION(1)%GELAT(IGPTOT))

CALL CALC_GELAM_GELAT (1,ZMU,GRID_DEFINITION(1)%GELAM,&
                     &       GRID_DEFINITION(1)%GELAT)

DEALLOCATE (ZMU)

!     Loop over scales defining the grids and calling SETUP_TRANS to
!     initialize the transform package.

SETUP_LOOP: DO JSCALE=2,N_WAVELET_SCALES

!     The transform package cannot distribute fields if the resolution is
!     too low. So, insist that transforms have truncation >=NSMIN_WAVELET.

  ISMAX = MAX (N_WAVELET_CUTOFFS(JSCALE-1), NSMIN_WAVELET)

  GRID_DEFINITION(JSCALE)%NSMAX = ISMAX

!     If this resolution has already been defined, copy its GRID_DEFINITION
!     NB: Pointer-equivalencing of arrays -- beware!!

  IF (ISMAX == GRID_DEFINITION(JSCALE-1)%NSMAX) THEN
    WRITE (NULOUT,*) 'Wavelet scale ',JSCALE,&
        &' uses the same transforms as the preceding scale'

    GRID_DEFINITION(JSCALE)%NSMAX       = GRID_DEFINITION(JSCALE-1)%NSMAX
    GRID_DEFINITION(JSCALE)%NRESOL_ID   = GRID_DEFINITION(JSCALE-1)%NRESOL_ID
    GRID_DEFINITION(JSCALE)%NDGLG       = GRID_DEFINITION(JSCALE-1)%NDGLG
    GRID_DEFINITION(JSCALE)%NSPEC2      = GRID_DEFINITION(JSCALE-1)%NSPEC2
    GRID_DEFINITION(JSCALE)%NGPTOT      = GRID_DEFINITION(JSCALE-1)%NGPTOT
    GRID_DEFINITION(JSCALE)%NGPTOTG     = GRID_DEFINITION(JSCALE-1)%NGPTOTG
    GRID_DEFINITION(JSCALE)%NGPTOTMX    = GRID_DEFINITION(JSCALE-1)%NGPTOTMX
    GRID_DEFINITION(JSCALE)%NPTRFLOFF   = GRID_DEFINITION(JSCALE-1)%NPTRFLOFF
    GRID_DEFINITION(JSCALE)%NUMP        = GRID_DEFINITION(JSCALE-1)%NUMP 
    GRID_DEFINITION(JSCALE)%NLOENG     => GRID_DEFINITION(JSCALE-1)%NLOENG
    GRID_DEFINITION(JSCALE)%GELAM      => GRID_DEFINITION(JSCALE-1)%GELAM
    GRID_DEFINITION(JSCALE)%GELAT      => GRID_DEFINITION(JSCALE-1)%GELAT
    GRID_DEFINITION(JSCALE)%NSTA       => GRID_DEFINITION(JSCALE-1)%NSTA
    GRID_DEFINITION(JSCALE)%NONL       => GRID_DEFINITION(JSCALE-1)%NONL
    GRID_DEFINITION(JSCALE)%NPTRFRSTLAT=> GRID_DEFINITION(JSCALE-1)%NPTRFRSTLAT
    GRID_DEFINITION(JSCALE)%NFRSTLAT   => GRID_DEFINITION(JSCALE-1)%NFRSTLAT
    GRID_DEFINITION(JSCALE)%NLSTLAT    => GRID_DEFINITION(JSCALE-1)%NLSTLAT
    GRID_DEFINITION(JSCALE)%MYMS       => GRID_DEFINITION(JSCALE-1)%MYMS
    GRID_DEFINITION(JSCALE)%NASM0      => GRID_DEFINITION(JSCALE-1)%NASM0

    CYCLE SETUP_LOOP
  ENDIF

!     Define the number of latitude rows and the number of gridpoints on
!     the equator-most rows. The grids are linear and not "reduced". (Grid
!     reduction has to be done very carefully at low truncations!)
!     The transform package insists that NDLON=2*NDGLG, so choose IDGL to be
!     factorizable into products of 2's, 3's and 5's to suit the FFTs.

  IDGL = (ISMAX + 2)/2
  CALL NEXT_MULTIPLE (IDGL)
  IDGL = 2*IDGL
  GRID_DEFINITION(JSCALE)%NDGLG = IDGL

!        Define the number of points in each row.

  ALLOCATE (GRID_DEFINITION(JSCALE)%NLOENG(IDGL))
  GRID_DEFINITION(JSCALE)%NLOENG(1:IDGL) = 2*IDGL

!       Setup the transform package

  CALL SETUP_TRANS (KSMAX=ISMAX, KDGL=IDGL, &
   &                KLOEN=GRID_DEFINITION(JSCALE)%NLOENG(:), &
   &                LDSPLIT=LSPLIT, KAPSETS=NAPSETS, &
   &                KRESOL=GRID_DEFINITION(JSCALE)%NRESOL_ID)

  WRITE(NULOUT,*) 'Defined an additional spectral resolution: id=', &
         &GRID_DEFINITION(JSCALE)%NRESOL_ID, ' truncation=',ISMAX, &
         &' number of gaussian latitudes=',IDGL

!       Interrogate the transform package to determine the data layout

  ALLOCATE(GRID_DEFINITION(JSCALE)%NPTRFRSTLAT(NPRGPNS))
  ALLOCATE(GRID_DEFINITION(JSCALE)%NFRSTLAT(NPRGPNS))
  ALLOCATE(GRID_DEFINITION(JSCALE)%NLSTLAT(NPRGPNS))
  ALLOCATE(GRID_DEFINITION(JSCALE)%NSTA(IDGL+NPRGPNS-1,NPRGPEW))
  ALLOCATE(GRID_DEFINITION(JSCALE)%NONL(IDGL+NPRGPNS-1,NPRGPEW))
  ALLOCATE(GRID_DEFINITION(JSCALE)%NASM0(0:ISMAX))
  ALLOCATE(ZMU(IDGL))

  CALL TRANS_INQ (KRESOL=      GRID_DEFINITION(JSCALE)%NRESOL_ID, &
                & KSPEC2=      GRID_DEFINITION(JSCALE)%NSPEC2, &
                & KGPTOT=      GRID_DEFINITION(JSCALE)%NGPTOT, &
                & KGPTOTG=     GRID_DEFINITION(JSCALE)%NGPTOTG, &
                & KGPTOTMX=    GRID_DEFINITION(JSCALE)%NGPTOTMX, &
                & KPTRFRSTLAT= GRID_DEFINITION(JSCALE)%NPTRFRSTLAT, &
                & KFRSTLAT=    GRID_DEFINITION(JSCALE)%NFRSTLAT, &
                & KLSTLAT=     GRID_DEFINITION(JSCALE)%NLSTLAT, &
                & KSTA=        GRID_DEFINITION(JSCALE)%NSTA, &
                & KONL=        GRID_DEFINITION(JSCALE)%NONL, &
                & KPTRFLOFF=   GRID_DEFINITION(JSCALE)%NPTRFLOFF, &
                & KNUMP=       GRID_DEFINITION(JSCALE)%NUMP, &
                & KASM0=       GRID_DEFINITION(JSCALE)%NASM0, &
                & PMU=         ZMU)

ALLOCATE(GRID_DEFINITION(JSCALE)%MYMS(GRID_DEFINITION(JSCALE)%NUMP))
CALL TRANS_INQ (KRESOL=GRID_DEFINITION(JSCALE)%NRESOL_ID, &
              & KMYMS= GRID_DEFINITION(JSCALE)%MYMS)

!       Calculate the latitudes and longitudes of the grid points

  IGPTOT = GRID_DEFINITION(JSCALE)%NGPTOT
  ALLOCATE(GRID_DEFINITION(JSCALE)%GELAM(IGPTOT))
  ALLOCATE(GRID_DEFINITION(JSCALE)%GELAT(IGPTOT))

  CALL CALC_GELAM_GELAT (JSCALE,ZMU,GRID_DEFINITION(JSCALE)%GELAM,&
                       &            GRID_DEFINITION(JSCALE)%GELAT)

  DEALLOCATE(ZMU)

ENDDO SETUP_LOOP

!      -----------------------------------------------------------------

RETURN

CONTAINS
  SUBROUTINE NEXT_MULTIPLE (K)
!      -----------------------------------------------------------------
!      Finds the smallest integer >=K which can be factorized into a
!      product of 2's 3's and 5's. The result is returned in K.
!      -----------------------------------------------------------------
  INTEGER K, ITEST

  DO
    ITEST = K
    DO WHILE (MOD(ITEST,5) == 0)
      ITEST = ITEST/5
    ENDDO
    DO WHILE (MOD(ITEST,3) == 0)
      ITEST = ITEST/3
    ENDDO
    DO WHILE (MOD(ITEST,2) == 0)
      ITEST = ITEST/2
    ENDDO
    IF (ITEST == 1) EXIT
    K = K+1
  ENDDO

  RETURN
  END SUBROUTINE NEXT_MULTIPLE 

  SUBROUTINE CALC_GELAM_GELAT (KSCALE,PMU,PELAM,PELAT)
!      -----------------------------------------------------------------
!      Calculate latitudes and longitudes of gridpoints.
!      -----------------------------------------------------------------

  USE YOMMP , ONLY : MYSETA, MYSETB
  USE YOMCST , ONLY : RPI

  INTEGER_M, INTENT(IN)  :: KSCALE
  REAL_B,    INTENT(IN)  :: PMU(:)
  REAL_B,    INTENT(OUT) :: PELAM(:), PELAT(:)
  INTEGER_M :: JLON, JGLAT, IOFF, ISTLON, IENDLON, ILAT

  IOFF=0
  ILAT=GRID_DEFINITION(KSCALE)%NPTRFLOFF

  DO JGLAT=GRID_DEFINITION(KSCALE)%NFRSTLAT(MYSETA), &
        &  GRID_DEFINITION(KSCALE)%NLSTLAT(MYSETA)
    ZLAT=ASIN(PMU(JGLAT))
    ILAT=ILAT+1
    ISTLON  = GRID_DEFINITION(KSCALE)%NSTA(ILAT,MYSETB)
    IENDLON = ISTLON-1 + GRID_DEFINITION(KSCALE)%NONL(ILAT,MYSETB)

    DO JLON=ISTLON,IENDLON
      ZLON=  REAL(JLON-1,JPRB)*2.0_JPRB*RPI &
         &  /REAL(GRID_DEFINITION(KSCALE)%NLOENG(JGLAT),JPRB)
      IOFF=IOFF+1
      PELAM(IOFF) = ZLON
      PELAT(IOFF) = ZLAT
    ENDDO
  ENDDO

  END SUBROUTINE CALC_GELAM_GELAT

END SUBROUTINE SUJBWAVTRANS
