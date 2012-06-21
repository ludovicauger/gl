C....................................................................
C
      SUBROUTINE SSEAGEO (KERR)
C
C...................................................................
C
C   Author: L. Phalippou
C   Revised: 29/03/95 Fast version
C
C.......................................................................
C
C  Input:
C  XINC : Incidence angle (for imaginery flat surface)
C  XAZI : Azimuth angle of observation (0=downwind, Pi=upwind)
C                              
C  Output:
C  ANGGAM:  specular direction for a facet 
C  ANGZEN: angles between the facet normal and Z
C  RWF   : Weighting function for slope due to geometry (i,j).
C  RCS2  : (Cos(delta))**2 where delta is the angle between the
C                vertical polarization of the facet and the vertical
C                polarization for the imaginery flat sea surface.
C
C Note:
C when the facet is hidden then RWF=0.
C when the facet experiences multiple reflection ANGZEN=999.(flag)
C.......................................................................
C
      IMPLICIT NONE
C      
C Input      
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sgeopth.h"
#include "Sgeosea.h"
C#include "Sseapar.h"
C
      INTEGER KERR      
C
C Output
C  Fill the COMMON /SGEOSEA/ and /SEAPAR/
C
C Local
      REAL ZSONDE(3),ZFACET(3),ZRAYINC(3),Z(3),ZHORIZ(3),ZREFPER(3)
      REAL ZPI, ZPI2
      REAL ZBETA,ZTGBE,ZALFA,ZCOSDEL
      REAL ZSBE,ZCBE,ZSAL,ZCAL,ZSXINC,ZCXINC,ZSXAZI,ZCXAZI,ZCGA
      REAL ZRAYLIM, ZRAYNORM, ZNORMRP, ZAUX
      REAL ZBNDUP, ZBNDCR
      REAL ZSTEPI,ZSTEP, ZPASREF, ZDEGRAD, ZINC, ZAZI
      INTEGER J,JI,JJ,JK,JIANG
      INTEGER INSL1
      REAL PPWDMX, PPSGF, PPIMIN, PPIMAX
      PARAMETER (PPWDMX=20., PPSGF=2.5, PPIMIN=52.5, PPIMAX=53.5)
C
C.......................................................................
C
      KERR=0
C     JPNSL must be EVEN for avoiding singular points zv=0 and zw=0
      IF ( MOD(JPNSL,2) .NE. 0 ) THEN
        PRINT*,'ERROR IN SUBROUTINE SSLOPE'
        PRINT*,'NUMBER OF SLOPE MUST BE EVEN... PROGRAM STOP',JPNSL
        KERR=-1
        STOP
      ENDIF
C      
      ZPI=ACOS(-1.)
      ZPI2=ZPI*0.5
      ZDEGRAD=ZPI/180.
C
C Initialize angles used in the tabulation of the reflection
C coefficients
      ZSTEP=ZPI2/(JPREF-1.)
      DO J=1,JPREF-1
        ANGREF(J)=ZSTEP*(J-1)
        CAREF(J)=COS(ANGREF(J))
        SAREF2(J)=1.-CAREF(J)*CAREF(J)
        CAREFI(J)=1./CAREF(J)
      ENDDO
      J=JPREF
      ANGREF(J)=ZPI2
      CAREF(J)=0.
      SAREF2(J)=1.
      CAREFI(J)=1.E30                 !infinity (but not used )
C      
C Initialization      
      ZRAYLIM=0.01
      Z(1)=0.
      Z(2)=0.
      Z(3)=1.
      INSL1=JPNSL-1
C      
C     COX AND MUNK standard deviation for windmax wind speed
C     The isotropic formula is taken.
C     It then assumed that sig**2=sigup**2+sigcr**2=2*sigup**2 
      ZBNDUP=PPSGF*SQRT(0.5*(0.003+PPWDMX*5.12E-3))/INSL1
      ZBNDCR=ZBNDUP
C
C     Slope components in (v,w,z):
      JK=0
      DO JJ=1,JPNSL/2
        DO JI=1,JPNSL
          ZAUX=(2*JI-JPNSL-1)*ZBNDUP
          JK=JK+1
          RZV(JK)=  ZAUX
          RZW(JK)=  (2*JJ-JPNSL-1)*ZBNDCR
          RZVWSQ(JK)=-0.5*(RZV(JK)*RZV(JK)+RZW(JK)*RZW(JK))
        ENDDO
      ENDDO
C      
      AINMIN=PPIMIN*ZDEGRAD
      AINMAX=PPIMAX*ZDEGRAD
      ZSTEPI=(AINMAX-AINMIN)/(JPIANG-1.)
C     Loop on incidence angles
      DO JIANG=1,JPIANG
        ZINC=AINMIN+(JIANG-1)*ZSTEPI
        ZAZI=0.
C      
        ZSXINC=SIN(ZINC) 
        ZCXINC=COS(ZINC)
        ZSXAZI=SIN(ZAZI)
        ZCXAZI=COS(ZAZI)
C      
C       Satellite vector
        ZSONDE(1)=ZSXINC*ZCXAZI
        ZSONDE(2)=ZSXINC*ZSXAZI
        ZSONDE(3)=ZCXINC
C
C       Horizontal polar vector
        ZHORIZ(1)=ZSXAZI
        ZHORIZ(2)=-ZCXAZI
        ZHORIZ(3)=0.
C
C       Loop on slopes
        DO JI=1,JPNSL2    
C         Slope elevation (ZBETA) and azimuth (ZALFA):
          ZTGBE= SQRT ( RZV(JI)**2 + RZW(JI)**2 )
          ZBETA=ATAN(ZTGBE)
          ZALFA=ACOS(RZV(JI)/ZTGBE)
          IF ( RZW(JI) .LT. 0. ) ZALFA=-ZALFA
C
          ZSBE=SIN(ZBETA)
          ZCBE=COS(ZBETA)
          ZSAL=SIN(ZALFA)
          ZCAL=COS(ZALFA)
C          
C         Normal to the facet
          ZFACET(1)=-ZSBE*ZCAL
          ZFACET(2)=-ZSBE*ZSAL
          ZFACET(3)=ZCBE
C
C         Angle between satellite vector and facet normal
          ZCGA = ZSONDE(1)*ZFACET(1) 
     .         + ZSONDE(2)*ZFACET(2)
     .         + ZSONDE(3)*ZFACET(3)        
          ANGGAM(JI,JIANG)=ACOS(ZCGA)
C
C         Geometrical weight for a facet
          RWF(JI,JIANG)=ZCGA/ZCBE
C          
C         If ZCGA is negative then the facet is hidden (shadowing)
C         and the contribution must be ignored. 
C         The following insures that the facet is ignored:
          IF (ZCGA.LT.0.) RWF(JI,JIANG)=0.
C          
C         Specular reflected vector
          ZRAYINC(1)=2.*ZCGA*ZFACET(1)-ZSONDE(1)
          ZRAYINC(2)=2.*ZCGA*ZFACET(2)-ZSONDE(2)
          ZRAYINC(3)=2.*ZCGA*ZFACET(3)-ZSONDE(3)
C
C         By geometry ZRAYINC is normed but numerical norm for safety
          ZRAYNORM=SQRT(ZRAYINC(1)**2+ZRAYINC(2)**2+ZRAYINC(3)**2)
          ZRAYINC(1)=ZRAYINC(1)/ZRAYNORM
          ZRAYINC(2)=ZRAYINC(2)/ZRAYNORM
          ZRAYINC(3)=ZRAYINC(3)/ZRAYNORM
C
C         Multiple reflection detection
C         If yes ANGZEN(JI,JIANG)=999.
          ANGZEN(JI,JIANG)=ACOS(ZRAYINC(3))
          IF (ZRAYINC(3).LT.ZRAYLIM) ANGZEN(JI,JIANG)=999.
C
C         Perpendicular reflected polar
          ZREFPER(1)=ZSONDE(2)*ZFACET(3)-ZSONDE(3)*ZFACET(2)
          ZREFPER(2)=ZSONDE(3)*ZFACET(1)-ZSONDE(1)*ZFACET(3)
          ZREFPER(3)=ZSONDE(1)*ZFACET(2)-ZSONDE(2)*ZFACET(1)
              
          ZNORMRP=SQRT(ZREFPER(1)**2+ZREFPER(2)**2+ZREFPER(3)**2)
          ZREFPER(1)=ZREFPER(1)/ZNORMRP
          ZREFPER(2)=ZREFPER(2)/ZNORMRP
          ZREFPER(3)=ZREFPER(3)/ZNORMRP
C
C         Polarisation rotation
          ZCOSDEL=   ZHORIZ(1)*ZREFPER(1)
     .             + ZHORIZ(2)*ZREFPER(2)
     .             + ZHORIZ(3)*ZREFPER(3)
          RCS2(JI,JIANG)=ZCOSDEL*ZCOSDEL
C
        ENDDO
      ENDDO
C
C     Prepare index and increment for interpolation
      ZPASREF=1./(ANGREF(2)-ANGREF(1))
      DO J=1,JPIANG
        DO JI=1,JPNSL2
C         index for interpolation of reflection coefficient        
          MIA(JI,J)=(ANGGAM(JI,J)-ANGREF(1))*ZPASREF+1
          MIA(JI,J)=MAX(MIA(JI,J),1)
          MIA(JI,J)=MIN(MIA(JI,J),JPREF-1)
          DIA(JI,J)=(ANGGAM(JI,J)-ANGREF(MIA(JI,J)))*ZPASREF
          DIA(JI,J)=MIN(DIA(JI,J),1.)
C          
C         index for interpolation of downwelling radiance
          MZA(JI,J)=(ANGZEN(JI,J)-ANGREF(1))*ZPASREF+1
          MZA(JI,J)=MAX(MZA(JI,J),1)
          MZA(JI,J)=MIN(MZA(JI,J),JPREF-1)
          DZA(JI,J)=(ANGZEN(JI,J)-ANGREF(MZA(JI,J)))*ZPASREF
          DZA(JI,J)=MIN(DZA(JI,J),1.)
        ENDDO
      ENDDO
C      
      RETURN
      END
