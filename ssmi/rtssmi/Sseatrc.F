C......................................................................
C
C......................................................................  C
      SUBROUTINE SSEATRC (JNPF,JPCHAN,KNPF,KCHAN,KPROF,KSAT,PST,PANGL)
C
C......................................................................
C
C   SEATRC (SEA Table Reflection Coefficient)
C   Author: L. Phalippou
C   Revised: 28/03/95 Version for fast model
C            27/04/95 New interface to avoid SST as a contol variable
C            31/05/95 Compute the slope emissivities
C......................................................................
C
C  Dielectric constant of sea water from Klein et Swift
C  as reported in Ulaby et al. 1986.
C
C  Input :
C
C  Output :
c  Fill the table of reflection coefficient of the COMMON /SSEAPAR/
C
C......................................................................
C
      USE YOMCHAN
      IMPLICIT NONE
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sgeocon.h"
#include "obs.h"
#include "Sgeosea.h"
#include "Sseapar.h"
#include "Sssmifrq.h"
C
C Input
      INTEGER JNPF
      INTEGER JPCHAN,KNPF,KSAT      
      INTEGER KCHAN(JPCHAN),KPROF(JPCHAN)
      REAL PST(JNPF),PANGL(KNPF)
C      
C Local
c     Salinity            
      REAL ZS,ZS2,ZS3
      PARAMETER (ZS=36.,ZS2=ZS*ZS,ZS3=ZS2*ZS)
      REAL ZSIGMA,ZA,ZB,ZT,ZT2,ZT3,ZDT,ZDT2,ZDT3,ZF,ZFI
      REAL ZEPSZER,ZTAU2PI,ZEPSREL,ZEPSIM,ZAUX,ZAUX2
      COMPLEX ZEPSIL(JPCHPF)
      COMPLEX ZCAUX,ZCAUX1
C
      REAL ZINCST,ZINC
      REAL ZRPER(JPREF,JPCHPF), ZRPAR(JPREF,JPCHPF)
      REAL ZFPER, ZFPAR, ZEORT, ZEPAR, ZAUX1
C
      REAL PPI
      PARAMETER (PPI=3.1415927)
C
      INTEGER J, JS, JF, JR, JZ, IPOLAR, JI, JK, JK1     
      INTEGER IOBS
C
      REAL DTR
      DATA DTR/0.0174533/           ! DEGS TO RADS = PI/180
C......................................................................
C
C     1. Dielectric constant
C
 100  CONTINUE
      DO IOBS=1,JNPF
      DO 110 J=1,NCHAN
        JS=KPROF(J)
        JF=KCHAN(J)
C       ZT=PST(JS)-273.15
        ZT=PST(IOBS)-273.15
        ZT2=ZT*ZT
        ZT3=ZT2*ZT
        ZF=FRQMIC(JF,KSAT)*1.E9
C
        ZA=1.+1.613E-5*ZT*ZS-3.656E-3*ZS+3.210E-5*ZS2-4.232E-7*ZS3
        ZEPSZER=ZA*(87.134-1.949E-1*ZT-1.276E-2*ZT2+2.491E-4*ZT3)-4.9
C
        ZB=1.+2.282E-5*ZT*ZS-7.638E-4*ZS-7.760E-6*ZS2+1.105E-8*ZS3
        ZTAU2PI=ZB*(1.1109E-10-3.824E-12*ZT+6.938E-14*ZT2-5.096E-16*ZT3)
C
        ZDT=25.-ZT
        ZDT2=ZDT*ZDT
        ZFI=ZDT*(2.033E-2+1.266E-4*ZDT+2.464E-6*ZDT2
     .      -ZS*(1.849E-5-2.551E-7*ZDT+2.551E-8*ZDT2))
        ZSIGMA=ZS*(0.18252-1.4619E-3*ZS+2.093E-5*ZS2-1.282E-7*ZS3)
        ZSIGMA=ZSIGMA*EXP(-ZFI)/(2.*PPI*8.854E-12)
C
        ZAUX=ZTAU2PI*ZF
        ZAUX2=1.+ZAUX*ZAUX
        ZEPSREL=4.9+ZEPSZER/ZAUX2
        ZEPSIM= ZAUX*ZEPSZER/ZAUX2+ZSIGMA/ZF
        ZEPSIM=-ZEPSIM
        ZEPSIL(J)=CMPLX(ZEPSREL,ZEPSIM)
 110  CONTINUE
C 
C     
C     2. Construct the reflection coefficient table
C
 200  CONTINUE
      DO 220 J=1,NCHAN
        JS=KPROF(J)
        DO 210 JR=1,JPREF-1
          ZCAUX=SQRT(ZEPSIL(J)-SAREF2(JR))
          ZCAUX1=ZEPSIL(J)*CAREF(JR)
          ZRPER(JR,J)=(ABS((CAREF(JR)-ZCAUX)/(CAREF(JR)+ZCAUX)))**2
          ZRPAR(JR,J)=(ABS((ZCAUX1-ZCAUX)/(ZCAUX1+ZCAUX)))**2
 210    CONTINUE
 220  CONTINUE 
C
C     Last sample is singular (PI/2)
      DO 225 J=1,NCHAN
        ZRPER(JPREF,J)=1.
        ZRPAR(JPREF,J)=1.
 225  CONTINUE 
C
C     3. Compute slope emissivities
C
      ZINCST=(JPIANG-1.)/(AINMAX-AINMIN)
C
      DO 230 J=1,KNPF
C       Index of incidence to use for GEOSEA tables
        ZINC=ASIN(SIN(PANGL(J)*DTR)*RATOE(KSAT)) !INCIDENCE ANGLE
        JZ=NINT((ZINC-AINMIN)*ZINCST)+1
        JZ=MAX(JZ,1)
        JZ=MIN(JZ,JPIANG)
        NINCI(J,IOBS)=JZ
230   CONTINUE        
C        
      DO 250 J=1,NCHAN
        IPOLAR=NPOL(KCHAN(J),KSAT)
        JS=KPROF(J)
        JZ=NINCI(JS,IOBS)
        DO 240 JI=1,JPNSL2
C         Compute the reflection coeff for each slope
          JK=MIA(JI,JZ)
          JK1=MIA(JI,JZ)+1
          ZFPER=(ZRPER(JK1,J)-ZRPER(JK,J))*DIA(JI,JZ)+ZRPER(JK,J)         
          ZFPAR=(ZRPAR(JK1,J)-ZRPAR(JK,J))*DIA(JI,JZ)+ZRPAR(JK,J)         
C         Facet emissivity (JI):
C         in the polarisation orthogonal to the incidence plane
          ZEORT=1.-ZFPER
C         in the polarisation parallel to the incidence plane
          ZEPAR=1.-ZFPAR
C         Emissivity and reflected radiance
          ZAUX1=RCS2(JI,JZ)*ZEPAR
          ZAUX2=RCS2(JI,JZ)*ZEORT
C         vertical polar
          IF (IPOLAR.EQ.1) PEMSL(JI,J,IOBS)=ZAUX1+ZEORT-ZAUX2
C         horizontal polar
          IF (IPOLAR.EQ.2) PEMSL(JI,J,IOBS)=ZEPAR-ZAUX1+ZAUX2
240     CONTINUE
C
250   CONTINUE
      ENDDO
C       
C
      RETURN
      END
