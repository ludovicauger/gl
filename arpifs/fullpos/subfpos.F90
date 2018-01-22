SUBROUTINE SUBFPOS(YDFPOS,YDHOSTGEOMETRY,YDMODEL,KFPCONF,CDTAG,CDXTAG,YDPOSGEOMETRY,YDXPOSGEOMETRY,YDPOSVAB)

!**** *SUBFPOS*  - INITIALIZE FULL-POS

!     PURPOSE.
!     --------
!        To interface and call the constructor of 'Fullpos' object (geometries, filters, interpolators ...
!        ... but not the fields list request which may vary from one invokation of the post-processor to another)

!**   INTERFACE.
!     ----------
!       *CALL* *SUBFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           YDHOSTGEOMETRY : host model geometry
!           KFPCONF : configuration of the post-processing :
!                     0 : vertical interpolation only (<CFPFMT='MODEL'>)
!                     1 : gridpoint post-processing, possibly with spectral filters (<NFPOS=1>)
!                     2 : gridpoint/spectral post-processing (spectral outputs possible) (<NFPOS=2>)
!           CDTAG   : label to be given to this object in case of single geometry
!           CXDTAG  : labels to be given to this object in case of multiple geometries
!           NB : CDTAG and CXDTAG are optional and exclusive
!           YDPOSGEOMETRY : requested post-processing geometry
!           YDXPOSGEOMETRY : requested post-processing multiple geometries
!           NB : YDPOSGEOMETRY and YDXPOSGEOMETRY are optional and exclusive
!           YDPOSVAB : vertical eta coordinates object for the post-processing

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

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
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib     20-May-2005 NFPWIDE moved to YOMFPDS
!      K. Yessad: 27-02-2007 Optimisation of distributed memory in FULL-POS
!      K. Yessad Aug-2007: allow to relax the C1 constraint (NDLNPR=0) in NH
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      R. El Khatib : 01-Mar-2012 LFPOS => NFPOS
!      R. El Khatib  24-Jul-2012 move out geometry setup + modularization of distribution
!      R. El Khatib  31-Jul-2012 Setup spectral transforms
!      R. El Khatib 27-Jul-2016 dynamic computation of halo width for interpolations over C+I+E
!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM    ,JPRB
USE YOMHOOK   ,ONLY : LHOOK   ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMFPC   , ONLY : CFPFMT, CFPDOM
USE YOMFPGEOMETRY, ONLY : LFPOSBUF
USE FULLPOS   , ONLY : TFPOS
USE YOMCT0    , ONLY : NFPOS
USE YOMVERT  , ONLY : TVAB, ALLOC_INIT_TVAB
                        
IMPLICIT NONE           
                        
TYPE(TFPOS)       ,INTENT(OUT) :: YDFPOS
TYPE(GEOMETRY)    ,INTENT(IN) :: YDHOSTGEOMETRY
TYPE(MODEL)       ,INTENT(IN) :: YDMODEL
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL :: KFPCONF
CHARACTER(LEN=*)  ,INTENT(IN), OPTIONAL :: CDTAG
CHARACTER(LEN=*)  ,INTENT(IN), OPTIONAL :: CDXTAG(:)
TYPE(GEOMETRY)    ,INTENT(IN), OPTIONAL :: YDPOSGEOMETRY
TYPE(GEOMETRY)    ,INTENT(IN), OPTIONAL :: YDXPOSGEOMETRY(:)
TYPE(TVAB)        ,INTENT(IN), OPTIONAL :: YDPOSVAB

CHARACTER (LEN = 35) ::  CLINE=' '
INTEGER(KIND=JPIM) :: J, IFPDOM, ISFXPRE_CNT, IFPROMA, IFPROMA_DEP, IFPWIDE_NAM, ICONF
LOGICAL :: LLNEWCL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sufpvert.intfb.h"
#include "suafn.intfb.h"
#include "sufpcnt.intfb.h"
#include "sufpd.intfb.h"
#include "sufpg.intfb.h"
#include "sufpf.intfb.h"
#include "sufpfilters.intfb.h"
#include "sufpios.intfb.h"
#include "sufpioh.intfb.h"
#include "sufpgeometry.intfb.h"
#include "sufpsc2_dep.intfb.h"
#include "sufpsc2.intfb.h"
#include "sufpezo.intfb.h"
#include "sufpwfpbuf.intfb.h"
#include "sufpwide.intfb.h"

#include "abor1.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBFPOS',0,ZHOOK_HANDLE)

CALL GSTATS(2001,0)

!     ------------------------------------------------------------------

!            0. PREPARATION
!               ===========

!            0.1 Configuration of the post-processor object

IF (PRESENT(KFPCONF)) THEN
  IF (KFPCONF < 0 .OR. KFPCONF > 2) THEN
    CALL ABOR1('SUBFPOS : ILLEGAL VALUE KFPCONF')
  ELSE
    ICONF=KFPCONF
  ENDIF
ELSE
  IF (CFPFMT == 'MODEL') THEN
    ICONF=0
  ELSE
    ICONF=NFPOS
  ENDIF
ENDIF

!            0.2 Tags of the post-processor object

IF (PRESENT(CDTAG)) THEN
  IF (PRESENT(CDXTAG)) THEN
    CALL ABOR1('SUBFPOS : CDTAG AND CDXTAG ARE EXCLUSIVE !')
  ELSE
    IF (CDTAG == ' ') THEN
      CALL ABOR1('SUBFPOS : CDTAG CANNOT BE A BLANK STRING !')
    ELSE
      IFPDOM=1
    ENDIF
  ENDIF
ELSE
  IF (PRESENT(CDXTAG)) THEN
    DO J=1,SIZE(CDXTAG)
      IF (CDXTAG(J) == ' ') EXIT
    ENDDO
    IF (J == 1) THEN
      CALL ABOR1('SUBFPOS : CDXTAG CANNOT BE AN ARRAY OF BLANK STRINGS !')
    ELSE
      IFPDOM=J-1
    ENDIF
  ELSE
    DO J=1,SIZE(CFPDOM)
      IF (CFPDOM(J) == ' ') EXIT
    ENDDO
    IF (J == 1) THEN
      CALL ABOR1('SUBFPOS : CFPDOM CANNOT BE AN ARRAY OF BLANK STRINGS !')
    ELSE
      IFPDOM=J-1
    ENDIF
  ENDIF
ENDIF
IF ( ICONF == 0) THEN
  IFPDOM=1
ENDIF
IF (IFPDOM > 0) WRITE(UNIT=NULOUT,FMT='('' NFPDOM = '',I2)') IFPDOM

!            0.3 Model-like geometries of the post-processor object

IF (ICONF /= 0) THEN
  IF (PRESENT(YDPOSGEOMETRY)) THEN
    IF (PRESENT(YDXPOSGEOMETRY)) THEN
      CALL ABOR1('SUBFPOS : YDPOSGEOMETRY AND YDXPOSGEOMETRY ARE EXCLUSIVE !')
    ELSEIF (IFPDOM > 1) THEN
      CALL ABOR1('SUBFPOS : USE YDXPOSGEOMETRY INSTEAD OF YDPOSGEOMETRY FOR MULTIPLE POST-PROCESSING GEOMETRIES')
    ENDIF
  ELSE
    IF (PRESENT(YDXPOSGEOMETRY)) THEN
      IF (IFPDOM  > SIZE(YDXPOSGEOMETRY)) THEN
        WRITE(UNIT=NULOUT,FMT='('' SIZE(YDXPOSGEOMETRY) = '',I2)') SIZE(YDXPOSGEOMETRY)
        CALL ABOR1('SUBFPOS : SIZE OF YDXPOSGEOMETRY LESS THAN EXPECTED NUMBER OF POST-PROCESSING GEOMETRIES !')
      ENDIF
    ENDIF
  ENDIF
ENDIF


!            1. GEOMETRY-RELATED NAMELISTS
!               ==========================

IF (.NOT.((ICONF == 0).OR.PRESENT(YDPOSGEOMETRY).OR.PRESENT(YDXPOSGEOMETRY))) THEN
  !*    Initialize full post processing (horizontal domains dimensions)
  WRITE(NULOUT,*) '------ Set up F-post processing domains ',CLINE
  CALL SUFPD(ICONF,YDHOSTGEOMETRY,CFPFMT,IFPDOM,CFPDOM)
ENDIF
IF (.NOT.((ICONF == 0).OR.PRESENT(YDPOSGEOMETRY).OR.PRESENT(YDXPOSGEOMETRY))) THEN
  !*    Full Post-processing (horizontal and vertical part)
  WRITE(NULOUT,*) '- Set up F-post processing, Horizontal  and Vertical geometries -',CLINE
  CALL SUFPG(YDHOSTGEOMETRY,CFPFMT,CFPDOM(1:IFPDOM))
ELSEIF (ICONF == 0) THEN
  !*    Full Post-processing (vertical coordinate only)
  WRITE(NULOUT,*) '- Set up F-post processing, Vertical geometry -',CLINE
  CALL SUFPG(YDHOSTGEOMETRY)
ENDIF


!*    Spectral filters
WRITE(NULOUT,*) ' == Full-Pos : setup spectral filters == ',CLINE
CALL SUFPF(ICONF,CFPFMT,IFPDOM,CFPDOM)

! sinon, prevoir CFPDOM, CFPFMT, IFPDOM :
! prevoir de pouvoir melanger plusieurs geometries a partir d'objets "geometry"
! CFPFMT ne doit plus être utilisé en aval car il vaut GAUSS ou LELAM obligatoirement => utiliser YFPCNT pour clarifier maintenant
! CFPDOM ne doit pas être utilisé (car il peut être repris d'un autre objet) => IL FAUT SPECIFIER UN LABEL A L'OBJET
! probleme : comment mettre un objet LAM dans le model global ?


!            2. OTHER NAMELISTS
!               ===============

!*    Initialize general I/O parameters
WRITE(NULOUT,*) ' == Full-Pos : setup I/O handling == ',CLINE
CALL SUFPIOS(IFPDOM,CFPDOM)

IFPROMA_DEP=YDHOSTGEOMETRY%YRDIM%NPROMA
IFPROMA=YDHOSTGEOMETRY%YRDIM%NPROMA
! this test just to avoid reading a useless namelist (though ...) 
IF (ICONF /= 0) THEN
  CALL SUFPSC2_DEP(IFPROMA_DEP)
  CALL SUFPSC2(IFPROMA,IFPWIDE_NAM)
ENDIF

IF (CFPFMT == 'LELAM') THEN
  ! an extension zone is supposed to exist ...
  CALL SUFPEZO
ENDIF


! -------- for now the hypothesis is that the list of model fields is fixed -------------
!*    Initialize Fullpos field names and descriptors
WRITE(NULOUT,*) '--- Set up Fullpos fields descriptors ',CLINE
LLNEWCL= .NOT.YDMODEL%YRML_GCONF%YGFL%YL%LGP &
  & .AND..NOT.YDMODEL%YRML_GCONF%YGFL%YI%LGP &
  & .AND..NOT.YDMODEL%YRML_GCONF%YGFL%YA%LGP &
  & .AND.YDMODEL%YRML_PHY_SLIN%YRPHNC%LENCLD2
CALL SUAFN(LLNEWCL,YDMODEL%YRML_GCONF%YGFL,ISFXPRE_CNT,ICONF)
! -------- this could be changed later (moving it down to cprep3/fullpos_drv) -------------



!            3. FULLPOS CONSTRUCTION
!               ====================

!*    Initialize control variables
WRITE(NULOUT,'('' == Full-Pos constructor : setup control variables == '')')
CALL SUFPCNT(ICONF,ISFXPRE_CNT,YDFPOS%YFPCNT)

!*    Initialize Fullpos horizontal output geometries
WRITE(NULOUT,'('' == Full-Pos constructor : setup geometries == '')')
IF (ICONF == 0) THEN
  CALL SUFPGEOMETRY(ICONF,YDFPOS%YFPGEOMETRY,IFPDOM,CFPDOM(1:IFPDOM),YDHOSTGEOMETRY,IFPROMA_DEP,IFPROMA,IFPWIDE_NAM)
ELSE
  CALL SUFPGEOMETRY(ICONF,YDFPOS%YFPGEOMETRY,IFPDOM,CFPDOM(1:IFPDOM),YDHOSTGEOMETRY,IFPROMA_DEP,IFPROMA,IFPWIDE_NAM,CDFMT=CFPFMT)
ENDIF


!*    Initialize Fullpos vertical eta coordinates
WRITE(NULOUT,'('' == Full-Pos constructor : setup output vertical eta coordinates == '')')
IF (PRESENT(YDPOSVAB)) THEN
  CALL SUFPVERT(YDFPOS%YFPVAB,YDPOSVAB)
ELSEIF(PRESENT(YDPOSGEOMETRY)) THEN
  CALL SUFPVERT(YDFPOS%YFPVAB,YDPOSGEOMETRY%YRVAB)
ELSEIF(PRESENT(YDXPOSGEOMETRY)) THEN
  ! check also that the vertical coordinates are all identical !!
  CALL SUFPVERT(YDFPOS%YFPVAB,YDXPOSGEOMETRY(1)%YRVAB)
ELSE
  CALL SUFPVERT(YDFPOS%YFPVAB)
ENDIF


!*    Initialize Fullpos spectral filters
WRITE(NULOUT,'('' == Full-Pos constructor : setup spectral filters == '')')
CALL SUFPFILTERS(YDHOSTGEOMETRY,IFPDOM,YDFPOS%YFPCNT,YDFPOS%YFPVAB,YDFPOS%YFPFILTERS)


!*    Initialize Fullpos horizontal interpolator
IF (LFPOSBUF(YDFPOS%YFPGEOMETRY)) THEN

  WRITE(NULOUT,'('' == Full-Pos constructor : setup halo for horizontal interpolations == '')')
  CALL SUFPWIDE(YDFPOS%YFPGEOMETRY,YDFPOS%YFPSTRUCT,YDHOSTGEOMETRY,IFPWIDE_NAM,YDFPOS%YFPGEOMETRY%YFPGEO_DEP)

  WRITE(NULOUT,'('' == Full-Pos constructor : setup standard interpolation weights == '')')
  CALL SUFPWFPBUF(YDFPOS%YFPGEOMETRY%YFPGEO_DEP,YDFPOS%YFPWSTD,YDFPOS%YFPSTRUCT,YDHOSTGEOMETRY)

ENDIF


!*    Initialize Fullpos I/Os
WRITE(NULOUT,'('' == Full-Pos constructor : setup I/O handlings == '')')
CALL SUFPIOH(YDFPOS%YFPGEOMETRY,YDFPOS%YFPVAB,YDFPOS%YFPIOH)

!     ------------------------------------------------------------------

CALL GSTATS(2001,1)

IF (LHOOK) CALL DR_HOOK('SUBFPOS',1,ZHOOK_HANDLE)

END SUBROUTINE SUBFPOS
