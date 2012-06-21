SUBROUTINE SUPM3A

!      *SUPM3A*  - First part setup of 3D Local Predictability Model.

!     Purpose.
!     --------
!           Setup YOMPM3A.

!     Interface.
!     ----------
!        *CALL* *SUPM3A*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.     
!     ----------     
!        None     

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30   (SUPM3D)
!        Modification : 95-03-16 (split of SUPM3D into SUPM3A and SUPM3B)
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEV
USE YOMLUN   , ONLY : NULNAM
USE YOMGC    , ONLY : GELAM    ,GELAT
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : NSTOP
USE YOMDYN   , ONLY : TSTEP
USE YOMGEM   , ONLY : NSTAGP
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMPM3A  , ONLY : JPPOINT  ,NLON     ,NGL      ,NTINC    ,&
            &NPMSTART ,NKVERT   ,QPRES    ,CCEXP    ,CCFILE   ,&
            &LTESK3D  ,LOPE     ,LCORR    ,LVERT    ,LASS     ,&
            &LRTRJ    ,LWTRJ    ,LP0      ,NPOINT   ,NINC     ,&
            &NCORR    ,NFIC     ,MPARAM   ,MSMAX    ,MLON     ,&
            &MGL      ,LOPP     ,NPMOUT


IMPLICIT NONE


#include "nampm3d.h"

INTEGER_M :: IROF(JPPOINT)
CHARACTER CLSUF*2

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDEB, IFIC, IFIN, INC, IULOUT, JTIEN

!     LOCAL REAL SCALARS
REAL_B :: ZVALH, ZVBH


!    Setup default value.

NPOINT = 1
NLON(1)= 1
NGL(1) = 8
LTESK3D = .TRUE.
LP0   = .FALSE.
LOPE = .FALSE.
LOPP = .FALSE.
LCORR= .FALSE.
LVERT= .TRUE.
LASS = .FALSE.
LWTRJ = .FALSE.
LRTRJ= .FALSE.
QPRES(1) = 85000._JPRB
NINC  = 12
NTINC = 12
NCORR = 1
MPARAM= 130
NPMOUT= 6


!     Read namelist

CALL POSNAM(NULNAM,'NAMPM3D')
READ(NULNAM,NAMPM3D)
IF (MPARAM /= 130.AND.MPARAM /= 129) THEN
  WRITE(NPMOUT,*) ' MPARAM Improper : ',MPARAM
  STOP
ENDIF
IF (LCORR) THEN
  IF (LVERT) THEN
    NCORR=NFLEV
  ELSE
    NCORR=7
  ENDIF
ENDIF
IF (LWTRJ) THEN
  IF (LRTRJ) THEN
    WRITE(NPMOUT,*) 'LWTRJ and LRTRJ can not be true together !!!'
    STOP
  ENDIF


!        Construction of the name of trajectory file

  IDEB=NSSSSS/3600
  IFIN=NSTOP*INT(TSTEP)/3600 + IDEB
  IF (IDEB < 10.AND.IFIN < 10) THEN
    WRITE(CCFILE(1),1000) NINDAT,IDEB,IFIN
  ELSEIF (IDEB < 10.AND.IFIN >= 10) THEN
    WRITE(CCFILE(1),1001) NINDAT,IDEB,IFIN
  ELSEIF (IDEB >= 10) THEN
    WRITE(CCFILE(1),1002) NINDAT,IDEB,IFIN
  ELSEIF (IDEB > 72.OR.IFIN > 72) THEN
    WRITE(NPMOUT,*) 'Warning : limit range 72 hours !! ',IDEB,IFIN
    STOP
  ELSE
    WRITE(NPMOUT,*) 'I don''t understand how we came here ! ',IDEB,IFIN
    STOP
  ENDIF
  1000 FORMAT('TRJ',I8,'E','0',I1,'0',I1)
  1001 FORMAT('TRJ',I8,'E','0',I1,I2)
  1002 FORMAT('TRJ',I8,'E',I2,I2)
  WRITE(NPMOUT,*) '   '
  WRITE(NPMOUT,*) 'Name of the file we used : ',CCFILE(1)
  WRITE(NPMOUT,*) '   '
ENDIF
IF (LRTRJ) THEN

!        Construction of the names of trajectory files

  NFIC=NSTOP/NTINC
  IF (NFIC > 30) THEN
    WRITE(NPMOUT,*) 'Too much files > 30 !! ',NFIC
    STOP
  ENDIF
  WRITE(NPMOUT,*) '   '
  WRITE(NPMOUT,*) 'Names of trajectory files :'
  IDEB=NSSSSS/3600
  INC = NTINC*INT(TSTEP)/3600
  IFIN=IDEB+INC
  DO IFIC=1,NFIC
    IF (IDEB < 10.AND.IFIN < 10) THEN
      WRITE(CCFILE(IFIC),1000) NINDAT,IDEB,IFIN
    ELSEIF (IDEB < 10.AND.IFIN >= 10) THEN
      WRITE(CCFILE(IFIC),1001) NINDAT,IDEB,IFIN
    ELSEIF (IDEB >= 10) THEN
      WRITE(CCFILE(IFIC),1002) NINDAT,IDEB,IFIN
    ELSEIF (IDEB > 72.OR.IFIN > 72) THEN
      WRITE(NPMOUT,*) 'Warning : limit range 72 hours !! ',IDEB,IFIN
      STOP
    ELSE
      WRITE(NPMOUT,*) 'I don''t understand how we come here !  ',IDEB,IFIN
      STOP
    ENDIF
    WRITE(NPMOUT,*) '                              ',CCFILE(IFIC)
    IDEB=IFIN
    IFIN=IFIN+INC
  ENDDO
  WRITE(NPMOUT,*) '  '
ENDIF

!     PRINTS
!     -------

IULOUT=NPMOUT
NPMOUT=0
WRITE(UNIT=NPMOUT,FMT='(''YOMPM3A : '')')
WRITE(UNIT=NPMOUT,FMT='(''Number of points : NPOINT = '',I4)') NPOINT
WRITE(UNIT=NPMOUT,FMT='(''LCORR : '',L6,''  NCORR : '',I2)')LCORR,NCORR
DO JTIEN=1,NPOINT
  IROF(JTIEN)=NLON(JTIEN)+NSTAGP(NGL(JTIEN))
  WRITE(UNIT=NPMOUT,FMT='(''Point number : '',I3,'' Latitude : ''&
   &,F6.2,''      Longitude : '',F6.2)') JTIEN &
   &,GELAT(IROF(JTIEN))*180._JPRB/RPI &
   &,GELAM(IROF(JTIEN))*180._JPRB/RPI
  WRITE(UNIT=NPMOUT,FMT='(''Level pressure : '',F8.0,'' hpa''&
   &)') QPRES(JTIEN)/100._JPRB 
ENDDO
IF (MPARAM == 130) WRITE(UNIT=NPMOUT,FMT='(''Calcul de Sigma T'')')
IF (MPARAM == 129) WRITE(UNIT=NPMOUT,FMT='(''Calcul de Sigma Z'')')

NPMOUT=IULOUT
RETURN
END SUBROUTINE SUPM3A
