SUBROUTINE ECHKREL(KSTEP)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX   ,NMSMAX
USE YOMLAP   , ONLY : NASN0
USE YEMLAP   , ONLY : NESM0    ,NCPL4M  ,NCPLN   
USE PTRSPOR  , ONLY : XRNM     ,XENM    ,XDIAN   ,XDIAM   ,XDIA
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *ECHKREL*

!     PURPOSE.
!     --------
!     This routine computes the relative deviation to mean orography.

!**   INTERFACE.
!     ----------
!     CALL ECHKREL(KSTEP)
!       KSTEP=1 distance between initial and mean orography
!       KSTEP=2 distance between  final  and mean orography, ratio

!     METHOD.
!     -------

!     AUTHORS.
!     --------
!      V. Ivanovici 99-09-21 from the CHKREL of ARPEGE
!      A. Bogatchev 03-09-26 Phasing to CY26_r4

!     MODIFICATIONS.
!     --------------

#endif

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KSTEP

!     LOCAL INTEGER SCALARS
INTEGER_M :: JM ,JN ,JR ,JQ ,JS ,JNMX ,JNX ,ILIM ,IR
!     LOCAL REAL SCALARS
REAL_B :: ZSUM, ZEPS, ZRA, ZSC

!     ------------------------------------------------------------------

ZEPS=1.E-10_JPRB

IF (KSTEP.EQ.1) THEN

  DO JN=0,NMSMAX
    ZSUM=_ZERO_ 
    DO JM=0,NCPL4M(JN)-1
      ZSUM=ZSUM + (XRNM(NESM0(JN)+JM)-XENM(NESM0(JN)+JM))**2
    ENDDO
    XDIAM(JN)=SQRT(ZSUM)
  ENDDO
  
  DO JN=0,NSMAX
    ILIM=NMSMAX-NCPLN(JN)+1
    ZSUM=_ZERO_ 
    DO JM=ILIM,NMSMAX
      DO JR=0,3
        ZSUM=ZSUM + (XRNM(NESM0(JM)+JR)-XENM(NESM0(JM)+JR))**2
      ENDDO
    ENDDO
    XDIAN(JN)=SQRT(ZSUM)
  ENDDO
  
! ADDITION ON ELIPSES

  ILIM=MIN(NMSMAX,NSMAX)
  DO JR=1,ILIM
    JS=ILIM-JR
    JNMX=NMSMAX-JS
    JNX=NSMAX-JS
    ZSC=REAL(JNX,JPRB)/REAL(JNMX,JPRB)
    ZSUM=_ZERO_
    DO JN=0,JR
      IR=JNMX*JNMX-JN*JN
      ZRA=ZSC*SQRT(REAL(IR,JPRB))
      JM=INT(ZRA+ZEPS)
      DO JQ=0,3
        ZSUM=ZSUM + (XRNM(NESM0(JN)+4*JM+JQ)-XENM(NESM0(JN)+4*JM+JQ))**2
      ENDDO
    ENDDO
    XDIA(JR)=SQRT(ZSUM)     
  ENDDO
  ZSUM=_ZERO_
  DO JQ=0,3
    ZSUM=ZSUM + (XRNM(NESM0(0)+JQ)-XENM(NESM0(0)+JQ))**2
  ENDDO
  XDIA(0)=SQRT(ZSUM)  
      
ELSE IF (KSTEP.EQ.2) THEN

  DO JN=0,NSMAX
    ILIM=NMSMAX-NCPLN(JN)+1
    ZSUM=_ZERO_ 
    DO JM=ILIM,NMSMAX
      DO JR=0,3
        ZSUM=ZSUM + (XRNM(NESM0(JM)+JR)-XENM(NESM0(JM)+JR))**2
      ENDDO
    ENDDO
    XDIAN(JN)=SQRT(ZSUM)/MAX(XDIAN(JN),ZEPS)
  ENDDO

  WRITE(NULOUT,'('' RELATIVE DEVIATION TO MEAN OROGRAPHY'',&
   &             ''  AS A FUNCTION OF WAVENUMBER (N)'',/,&
   &             '' (N,D=(Rf-Rm)/(Ri-Rm))'')')
  WRITE(NULOUT,'((I6,F12.2))') (JN,XDIAN(JN),JN=0,NSMAX)

  DO JN=0,NMSMAX
    ZSUM=_ZERO_ 
    DO JM=0,NCPL4M(JN)-1
      ZSUM=ZSUM + (XRNM(NESM0(JN)+JM)-XENM(NESM0(JN)+JM))**2
    ENDDO
    XDIAM(JN)=SQRT(ZSUM)/MAX(XDIAM(JN),ZEPS)
  ENDDO
  
  WRITE(NULOUT,'('' RELATIVE DEVIATION TO MEAN OROGRAPHY'',&
   &             ''  AS A FUNCTION OF WAVENUMBER (M)'',/,&
   &             '' (M,D=(Rf-Rm)/(Ri-Rm))'')')
  WRITE(NULOUT,'((I6,F12.2))') (JN,XDIAM(JN),JN=0,NMSMAX)

  ILIM=MIN(NMSMAX,NSMAX)
  DO JR=1,ILIM
    JS=ILIM-JR
    JNMX=NMSMAX-JS
    JNX=NSMAX-JS
    ZSC=REAL(JNX,JPRB)/REAL(JNMX,JPRB)
    ZSUM=_ZERO_
    DO JN=0,JR
      IR=JNMX*JNMX-JN*JN
      ZRA=ZSC*SQRT(REAL(IR,JPRB))
      JM=INT(ZRA+ZEPS)
      DO JQ=0,3
        ZSUM=ZSUM + (XRNM(NESM0(JN)+4*JM+JQ)-XENM(NESM0(JN)+4*JM+JQ))**2
      ENDDO
    ENDDO
    XDIA(JR)=SQRT(ZSUM)/MAX(XDIA(JR),ZEPS)     
  ENDDO
  ZSUM=_ZERO_
  DO JQ=0,3
    ZSUM=ZSUM + (XRNM(NESM0(0)+JQ)-XENM(NESM0(0)+JQ))**2
  ENDDO
  XDIA(0)=SQRT(ZSUM)/MAX(XDIA(0),ZEPS)  
       
  WRITE(NULOUT,'('' MAX OF THE RELATIVE DEVIATION TO MEAN OROGRAPHY'',&
   &             ''  AS A FUNCTION OF RADIAL WAVENUMBER'',/,&
   &             '' (K,D=(Rf-Rm)/(Ri-Rm))'')')
  WRITE(NULOUT,'((I6,F12.2))') (JN,XDIA(JN),JN=0,ILIM)
 
ENDIF

RETURN
END SUBROUTINE ECHKREL


