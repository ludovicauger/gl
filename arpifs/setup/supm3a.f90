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


      USE YOMDIM   , ONLY : NFLEV
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMCST   , ONLY : RPI
      USE YOMCT0   , ONLY : NSTOP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NSTAGP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMPM3A  , ONLY : JPPOINT  ,NLON     ,NGL      ,NTINC    ,
     &            NPMSTART ,NKVERT   ,QPRES    ,CCEXP    ,CCFILE   ,
     &            LTESK3D  ,LOPE     ,LCORR    ,LVERT    ,LASS     ,
     &            LRTRJ    ,LWTRJ    ,LP0      ,NPOINT   ,NINC     ,
     &            NCORR    ,NFIC     ,MPARAM   ,MSMAX    ,MLON     ,
     &            MGL      ,LOPP

      IMPLICIT LOGICAL (L)

#include "nampm3d.h"

      INTEGER IROF(JPPOINT)
      CHARACTER CLSUF*2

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
      QPRES(1) = 85000.
      NINC  = 12
      NTINC = 12 
      NCORR = 1
      MPARAM= 130


!     Read namelist

      CALL POSNAM(NULNAM,'NAMPM3D')
      READ(NULNAM,NAMPM3D)
      IF (MPARAM.NE.130.AND.MPARAM.NE.129) THEN
        WRITE(0,*) ' MPARAM Improper : ',MPARAM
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
          WRITE(0,*) 'LWTRJ and LRTRJ can not be true together !!!'
          STOP
        ENDIF   

!        Construction of the name of trajectory file

        IDEB=NSSSSS/3600
        IFIN=NSTOP*INT(TSTEP)/3600 + IDEB    
        IF (IDEB.LT.10.AND.IFIN.LT.10) THEN
          WRITE(CCFILE(1),1000) NINDAT,IDEB,IFIN
        ELSEIF (IDEB.LT.10.AND.IFIN.GE.10) THEN
          WRITE(CCFILE(1),1001) NINDAT,IDEB,IFIN
        ELSEIF (IDEB.GE.10) THEN
          WRITE(CCFILE(1),1002) NINDAT,IDEB,IFIN
        ELSEIF (IDEB.GT.72.OR.IFIN.GT.72) THEN
          WRITE(0,*) 'Warning : limit range 72 hours !! ',IDEB,IFIN
          STOP    
        ELSE
          WRITE(0,*) 'I don''t understand how we came here ! '
     &     ,IDEB,IFIN
          STOP
        ENDIF       
 1000   FORMAT('TRJ',I8,'E','0',I1,'0',I1)
 1001   FORMAT('TRJ',I8,'E','0',I1,I2)
 1002   FORMAT('TRJ',I8,'E',I2,I2)
        WRITE(0,*) '   '
        WRITE(0,*) 'Name of the file we used : ',CCFILE(1)
        WRITE(0,*) '   '
      ENDIF   
      IF (LRTRJ) THEN

!        Construction of the names of trajectory files

        NFIC=NSTOP/NTINC
        IF (NFIC.GT.30) THEN
          WRITE(0,*) 'Too much files > 30 !! ',NFIC
          STOP
        ENDIF
        WRITE(0,*) '   '
        WRITE(0,*) 'Names of trajectory files :' 
        IDEB=NSSSSS/3600
        INC = NTINC*INT(TSTEP)/3600
        IFIN=IDEB+INC
        DO IFIC=1,NFIC   
          IF (IDEB.LT.10.AND.IFIN.LT.10) THEN
            WRITE(CCFILE(IFIC),1000) NINDAT,IDEB,IFIN
          ELSEIF (IDEB.LT.10.AND.IFIN.GE.10) THEN
            WRITE(CCFILE(IFIC),1001) NINDAT,IDEB,IFIN
          ELSEIF (IDEB.GE.10) THEN
            WRITE(CCFILE(IFIC),1002) NINDAT,IDEB,IFIN
          ELSEIF (IDEB.GT.72.OR.IFIN.GT.72) THEN
            WRITE(0,*) 'Warning : limit range 72 hours !! ',IDEB,IFIN
            STOP    
          ELSE
            WRITE(0,*) 'I don''t understand how we come here !  '
     &       ,IDEB,IFIN
            STOP
          ENDIF       
          WRITE(0,*) '                              ',CCFILE(IFIC)
          IDEB=IFIN
          IFIN=IFIN+INC   
        ENDDO
        WRITE(0,*) '  '
      ENDIF        

!     PRINTS
!     -------

      IULOUT=NULOUT
      NULOUT=0  
      WRITE(UNIT=NULOUT,FMT='(''YOMPM3A : '')')            
      WRITE(UNIT=NULOUT,FMT='(''Number of points : NPOINT = ''
     & ,I4)') NPOINT
      WRITE(UNIT=NULOUT,FMT='(''LCORR : '',L6,''  NCORR : '',I2)')
     & LCORR,NCORR 
      DO JTIEN=1,NPOINT
        IROF(JTIEN)=NLON(JTIEN)+NSTAGP(NGL(JTIEN))
        WRITE(UNIT=NULOUT,FMT='(''Point number : '',I3,'' Latitude : ''
     &   ,F6.2,''      Longitude : '',F6.2)') JTIEN
     &   ,GELAT(IROF(JTIEN))*180./RPI
     &   ,GELAM(IROF(JTIEN))*180./RPI
        WRITE(UNIT=NULOUT,FMT='(''Level pressure : '',F8.0,'' hpa''
     &   )') QPRES(JTIEN)/100. 
      ENDDO
      IF (MPARAM.EQ.130) 
     &   WRITE(UNIT=NULOUT,FMT='(''Calcul de Sigma T'')')
      IF (MPARAM.EQ.129) 
     &   WRITE(UNIT=NULOUT,FMT='(''Calcul de Sigma Z'')')

      NULOUT=IULOUT 
      RETURN
      END SUBROUTINE SUPM3A
