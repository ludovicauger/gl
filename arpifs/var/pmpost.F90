SUBROUTINE PMPOST

!      *PMPOST*  - Post process operational forecast.

!     Purpose.
!     --------
!           Post process operational forecast.

!     Interface.
!     ----------
!        *CALL* *PMPOST*

!        Explicit arguments :     
!        --------------------     
!         None.        

!        Implicit arguments :
!        --------------------
!        YOMPM3D

!     Method.
!     -------
!        See documentation

!     Externals.         
!     ----------            


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup   *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-11-07
!        Modified : 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMLUN   , ONLY : NULOUT
USE YOMPM3A  , ONLY : NLON     ,NGL      ,QPRES    ,CCEXP    ,&
            &NPOINT   ,NPMOUT
USE YOMGC    , ONLY : GELAM    ,GELAT    ,OROG
USE YOMCST   , ONLY : RPI
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMOP    , ONLY : CFNISH
USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ


IMPLICIT NONE



REAL_B :: ZTF(0:NFLEVL),ZSPEC(NSPEC2),ZREEL(NBDYSZ)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGL, ILON, IULOUT, JECH, JLEV, JSE, JTIEN

!     LOCAL REAL SCALARS
REAL_B :: ZPRES, ZSOL, ZTPP, ZOROG




IULOUT=NPMOUT
NULOUT=0
WRITE(NULOUT,*) '   '
WRITE(NULOUT,*)' PMPOST ------> Post process operational forecast  '
WRITE(NULOUT,*) '   '

DO JECH=24,72,24
  NSSSSS=JECH*3600
  IF (JECH == 24) THEN
    CFNISH='FICOPE86400'
  ELSEIF (JECH == 48) THEN
    CFNISH='FICOPE172800'
  ELSEIF (JECH == 72) THEN
    CFNISH='FICOPE259200'
  ELSE
    WRITE(NULOUT,*) ' Pb in PMPOST, JECH : ',JECH
    STOP
  ENDIF

  WRITE(NULOUT,*) 'Reading of file : ',CFNISH
  CALL SUINIF(0)

  DO JTIEN=1,NPOINT

    ILON=NLON(JTIEN)
    IGL=NGL(JTIEN)
    ZOROG=OROG(ILON+NSTAGP(IGL))
    ZPRES=QPRES(JTIEN)
    DO JLEV=1,NFLEVL
      DO JSE=1,NSPEC2
        ZSPEC(JSE)=SPA3(JLEV,JSE,3)
      ENDDO
      CALL SPEREESM(1,1,ZSPEC,ZREEL)
      ZTF(JLEV)=ZREEL(ILON+NSTAGP(IGL))
    ENDDO

    DO JSE=1,NSPEC2
      ZSPEC(JSE)=SPA2(JSE,1)
    ENDDO
    CALL SPEREESM(1,1,ZSPEC,ZREEL)
    ZSOL=EXP(ZREEL(ILON+NSTAGP(IGL)))

    CALL PMOP(ZPRES,ZOROG,ZSOL,ZTPP,ZTF)

    WRITE(25,4000) GELAT(ILON+NSTAGP(IGL))*180._JPRB/RPI &
     &,              GELAM(ILON+NSTAGP(IGL))*180._JPRB/RPI &
     &,ZPRES/100._JPRB,CCEXP,NINDAT,REAL(JECH,JPRB)&
     &,ZTPP,99.999_JPRB 

  ENDDO

ENDDO
STOP
4000 FORMAT(F5.2,' ',F6.2,' ',F5.0,' ',A8,' ',I8,' ',F3.0,' ',F6.2,' ',F6.3)


RETURN
END SUBROUTINE PMPOST
