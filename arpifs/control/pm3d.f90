SUBROUTINE PM3D

!      *PM3D*  - Head of 3D local predictability model.

!     Purpose.
!     --------
!           Control 3D local predictability model.

!     Interface.
!     ----------
!        *CALL* *PM3D*

!        Explicit arguments :     
!        --------------------     
!         None.        

!        Implicit arguments :
!        --------------------
!        YOMPM3D

!     Method.
!     -------
!        See documentation :
!             Forecast of operationel forecast skill with the adjoint
!             of a primitive equation model (MWR, Vol. 125, No 11 2984-2997)

!     Externals.         PMTRA  : Initialyse trajectory
!     ----------         PMSUOP : Initialyse local obs operator   


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NSTOP
USE YOMCT2   , ONLY : NSTOP2
USE YOMDYN   , ONLY : TSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMPM3A  , ONLY : NLON     ,NGL      ,QPRES    ,CCEXP    ,&
            &LTESK3D  ,LOPE     ,LCORR    ,LVERT    ,LWTRJ    ,&
            &LP0      ,NPOINT   ,NINC     ,NCORR    ,MPARAM   ,&
            &LOPP     ,NPMOUT
USE YOMPM3B  , ONLY : RESU
USE YOMGC    , ONLY : GELAM    ,GELAT
USE YOMCST   , ONLY : RPI      ,RG
USE YOMRIP   , ONLY : NINDAT
USE YOMGEM   , ONLY : NSTAGP


IMPLICIT NONE



INTEGER_M :: IROF(NPOINT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IECH, IJGL, IJLON, ILON, IPLUS, ISTOP, IULOUT, JC, JTEMP, JTIEN

!     LOCAL REAL SCALARS
REAL_B :: ZPARAM, ZPRES, ZVAR


IULOUT=NULOUT
NULOUT=NPMOUT
WRITE(NULOUT,*) '   '
WRITE(NULOUT,*)' PM3D ------> Head of local predictability model  '
WRITE(NULOUT,*) '   '

!     Post process initial variances

IF (LOPP) CALL PMPPST

!     Post process operational forecast

IF (LOPE) CALL PMPOST

!     Setup Covariance matrix.

IF (.NOT.LWTRJ.AND..NOT.LTESK3D) CALL PMSUP0


!     Setup trajectory.

NULOUT=IULOUT
CALL PMTRA
IULOUT=NULOUT
NULOUT=NPMOUT

!     Write trajectory

IF (LWTRJ) CALL PMCTRA

!     Temporal loop.


IECH=0
ISTOP=NSTOP
DO JTEMP=0,ISTOP,NINC
  IECH=IECH+1
  NSTOP2=JTEMP
  NSTOP=JTEMP
  WRITE(NULOUT,*) '   '
  WRITE(NULOUT,*) ' Time in hour : ',REAL(JTEMP,JPRB)*TSTEP/3600._JPRB
  WRITE(NULOUT,*) '   '

!     Spatial loop  

  DO JTIEN=1,NPOINT
    IJLON=NLON(JTIEN)
    IJGL=NGL(JTIEN)
    IROF(JTIEN)=IJLON+NSTAGP(IJGL)
    ZPRES=QPRES(JTIEN)

    IF (.NOT.LCORR) THEN
      WRITE(NULOUT,*) '   '
      WRITE(NULOUT,*) 'Longitude : ',GELAM(IROF(JTIEN))*180._JPRB/RPI
      WRITE(NULOUT,*) 'Latitude  : ',GELAT(IROF(JTIEN))*180._JPRB/RPI
      WRITE(NULOUT,*) '   '
    ELSEIF (.NOT.LVERT) THEN
      IPLUS=(NCORR-1)/2
      ILON=IJLON-IPLUS
      WRITE(0,*) '   '
      WRITE(0,*) 'Longitude des points : '
      DO JC=1,NCORR
        WRITE(0,*) '                        ',GELAM(IROF(JTIEN))*&
         &180._JPRB/RPI
        ILON=ILON+1
      ENDDO
      WRITE(0,*) '   '
    ENDIF

    IF (LTESK3D) THEN

!        Test mode

      CALL PMTEST(JTEMP,IJLON,IJGL)

    ELSE

!        Predictability mode

!      1 --------> Compute obs operator


      CALL PMSUOP(JTIEN,JTEMP,IJLON,IJGL,ZPRES,ZPARAM)
      RESU(JTIEN,IECH,1)=ZPARAM

!      2 --------> Compute variance


      NULOUT=IULOUT
      CALL PMAD
      IULOUT=NULOUT
      NULOUT=0
      IF (.NOT.LCORR) THEN
        CALL PMVAR(ZVAR,IJLON,IJGL,JTEMP,JTIEN)
        RESU(JTIEN,IECH,2)=ZVAR
      ELSE
        CALL PMVARC
      ENDIF

    ENDIF

  ENDDO
ENDDO

!        Prints of the results

IF (.NOT.LTESK3D) THEN
  REWIND(35)
  IF (.NOT.LCORR) THEN
    DO JTIEN=1,NPOINT
      WRITE(NULOUT,*) '*****************************'
      WRITE(NULOUT,*) '  '
      WRITE(NULOUT,*) 'Results point Nr : ',JTIEN &
       &,'  Longitude : ',GELAM(IROF(JTIEN))*180._JPRB/RPI &
       &,'  Latitude  : ',GELAT(IROF(JTIEN))*180._JPRB/RPI
      WRITE(NULOUT,*) '   '
      IECH=0
      DO JTEMP=0,ISTOP,NINC
        IECH=IECH+1
        IF (MPARAM == 129) THEN
          WRITE(NULOUT,5000) REAL(JTEMP,JPRB)*TSTEP/3600._JPRB &
           &,RESU(JTIEN,IECH,1)/RG,SQRT(RESU(JTIEN,IECH,2))/RG
          WRITE(35,5001) GELAT(IROF(JTIEN))*180._JPRB/RPI &
           &,GELAM(IROF(JTIEN))*180._JPRB/RPI &
           &,QPRES(JTIEN)/100._JPRB,CCEXP,NINDAT,REAL(JTEMP,JPRB)*TSTEP/&
           &3600._JPRB &
           &,RESU(JTIEN,IECH,1)/RG,SQRT(RESU(JTIEN,IECH,2))/RG 
        ELSEIF (MPARAM == 130) THEN
          WRITE(NULOUT,4000) REAL(JTEMP,JPRB)*TSTEP/3600._JPRB &
           &,RESU(JTIEN,IECH,1),SQRT(RESU(JTIEN,IECH,2))
          WRITE(35,4001) GELAT(IROF(JTIEN))*180._JPRB/RPI &
           &,GELAM(IROF(JTIEN))*180._JPRB/RPI &
           &,QPRES(JTIEN)/100._JPRB,CCEXP,NINDAT,REAL(JTEMP,JPRB)*TSTEP/&
           &3600._JPRB &
           &,RESU(JTIEN,IECH,1),SQRT(RESU(JTIEN,IECH,2)) 
        ENDIF
      ENDDO
    ENDDO

  ENDIF
  4000 FORMAT('Range : ',F5.0,'  Tempe : ',F6.2,'  Standard dev. : ',F6.3)
  4001 FORMAT(F5.2,' ',F6.2,' ',F5.0,' ',A8,' ',I8,' ',F3.0,' ',F6.2,' ',F6.3)
  5000 FORMAT('Range : ',F5.0,'  Geopot : ',F6.0,'  Standard dev. : ',F6.2)
  5001 FORMAT(F5.2,' ',F6.2,' ',F5.0,' ',A8,' ',I8,' ',F3.0,' ',F6.0 &
   &,' ',F6.2)     

ENDIF

RETURN
END SUBROUTINE PM3D
