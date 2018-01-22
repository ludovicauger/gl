SUBROUTINE SUFPF(KFPCONF,CDFPFMT,KFPDOM,CDFPDOM)

!**** *SUFPF*  - SET UP POST-PROCESSING SPECTRAL FILTER

!     PURPOSE.
!     --------
!        To initialize the profile of the spectral post-processing filter

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPF*

!        EXPLICIT ARGUMENTS
!        --------------------
!           KFPCONF : configuration of the post-processing :
!                     0 : vertical interpolation only (<CFPFMT='MODEL'>)
!                     1 : gridpoint post-processing, possibly with spectral filters (<NFPOS=1>)
!                     2 : gridpoint/spectral post-processing (spectral outputs possible) (<NFPOS=2>)
!           CDFPFMT : output grid format
!           KFPDOM : number of output domains
!           CDFPDOM : names of the output domains

!       IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!     R. El Khatib : 01-04-09 : enable filtering for ECMWF and for spectra + cleanings
!     R. El Khatib : 01-08-07 Pruning options
!     R. El Khatib : 03-04-17 Fullpos improvments
!     R. El Khatib : 03-08-26 LFPMAT (bugfix)
!     M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!     R. El Khatib : 04-03-25 LFPWRFIL ,LFPRDFIL
!     F. Taillefer : 06-04-01 prepare ALADIN filters
!     R. El Khatib : 03-Feb-2009 Bugfix Filters in Arpege applied only if the
!                    target geometry is coarser than the model one.
!     K. Yessad    : Nov 2010 new treatment for stretched geometry.
!    R. El Khatib : 19-Jul-2012 NSPFIL*
!    R. El Khatib : 08-Aug-2012 Move the setup of gaussian filters to sposgf
!                               + replace model variables by transforms variables
!    R. El Khatib : 22-Aug-2012 LFPFIL switched off via the computation of NFMAX
!                   if spectral outputs because then the role of low-pass filter
!                   should be played by the target truncations. Anyway this
!                   filter can be re-activated by setting NFMAX in namelist
!    R. El Khatib : 12-Apr-2012 NFPREADALL
!    R. El Khatib : 27-May-2013 Compute matrixes here
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!    R. El Khatib : 09-Aug-2013 Protection against useless matrix usage
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULNAM
USE YOMCT0   , ONLY : LELAM, LARPEGEF
USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPLUX   ,NFPGUX   ,RDELX    ,RDELY 
USE YOMFPG   , ONLY : NFPMAX   ,FPSTRET
USE YOMFPF   , ONLY : NFMAX    ,RFPBED   ,NFPCMAX  ,&
 & LFPBED  ,LFPWRFIL ,LFPRDFIL ,NFPGLFI  ,NFPREADALL,RFPMAXDEV,&
 & CFPDILA  ,CFPCONT  ,CFPMATRD ,CFPMATWR ,RFPSEL, RFPLTF
USE YOMCST   , ONLY : RPI, RA 

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KFPCONF
CHARACTER(LEN=*),   INTENT(IN) :: CDFPFMT
INTEGER(KIND=JPIM), INTENT(IN) :: KFPDOM
CHARACTER(LEN=*),   INTENT(IN) :: CDFPDOM(KFPDOM)

INTEGER(KIND=JPIM) :: J

REAL(KIND=JPRB) :: Z1, Z2, ZEPS, ZNFMAX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "posnam.intfb.h"

#include "namfpf.nam.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPF',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

ZEPS=1.E-10_JPRB

!*       1.    SET DEFAULT VALUES
!              ------------------

LFPBED=.TRUE.
NFPGLFI=12

LFPWRFIL=.FALSE.
LFPRDFIL=.FALSE.


IF (LELAM) THEN
  RFPBED=0.0_JPRB
  RFPLTF=6._JPRB
ELSE
! Default value of RFPBED for continuity with the previous formulation ;
! gives roughly RFPBED = 3.08
  RFPBED=-LOG(LOG(9._JPRB)/48._JPRB)
  RFPLTF=4._JPRB
ENDIF

DO J=1,KFPDOM
  IF (KFPCONF==1) THEN
    IF (CDFPFMT == 'GAUSS') THEN
      NFMAX(J)=NINT(REAL(NFPMAX(J),JPRB)*FPSTRET)
    ELSEIF (CDFPFMT == 'LALON') THEN
      ! This default value considers the local equivalent of a quadratic gaussian grid
      Z1=(360._JPRB*REAL(NLON(J),JPRB)/MAX(RDELX(J)*REAL(NLON(J)-1,JPRB),ZEPS)-1.0_JPRB)/3._JPRB
      Z2=(360._JPRB*REAL(NLAT(J),JPRB)/MAX(RDELY(J)*REAL(NLAT(J)-1,JPRB),ZEPS)-1.0_JPRB)/3._JPRB
      ZNFMAX=MIN(Z1,Z2)
      NFMAX(J)=INT(ZNFMAX)
    ELSE
      ! This default value considers the local equivalent of a quadratic gaussian grid
      Z1=(2._JPRB*RPI*RA*REAL(NFPLUX,JPRB)/MAX(RDELX(J)*REAL(NFPLUX-1,JPRB),ZEPS)-1.0_JPRB)/3._JPRB
      Z2=(2._JPRB*RPI*RA*REAL(NFPGUX,JPRB)/MAX(RDELY(J)*REAL(NFPGUX-1,JPRB),ZEPS)-1.0_JPRB)/3._JPRB
      ZNFMAX=MIN(Z1,Z2)
      NFMAX(J)=INT(ZNFMAX)
    ENDIF
  ELSE
    NFMAX(J)=0
  ENDIF
  RFPSEL(J)=1.0_JPRB
  CFPMATRD(J)='matrix.fil.'//CDFPDOM(J)
  CFPMATWR(J)='matrix.fil.'//CDFPDOM(J)
ENDDO

NFPCMAX=0
RFPMAXDEV=1.E-10_JPRB

NFPREADALL=1

CFPDILA='MATDILA'
CFPCONT='MATCONT'

!*       2.    READ NAMELIST
!              -------------

CALL POSNAM(NULNAM,'NAMFPF')
READ(NULNAM,NAMFPF)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPF
