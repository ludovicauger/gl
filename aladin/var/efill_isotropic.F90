SUBROUTINE EFILL_ISOTROPIC(YDGEOMETRY,KVALUE,KMVALUE,KFLEV,KSTART,KEND,KSPEC,P1DG,P2DL,CDSPACE)

!**** *EFILL_ISOTROPIC*  - Fill isotropically a 2D array with the information
!                          provided by a 1D vector

!     Purpose.
!     --------
!        In Aladin 3DVAR, many relations assume isotropic fields, either
!      spectrally or in gridpoint. Here, we try to solve in a numerically
!      sound way the expansion of a 1D horizontal profile into a 2D full
!      field, under the constraint of isotropy:

!      - in spectral space: distribute the total wave energy along the
!        isopleths of an ellipse with
!        k*^2 = NSMAX^2 ( (m/NMSMAX)^2 + (n/NSMAX)^2 )

!      - in gridpoint space: distribute P(s) such as
!        s^2 = x^2 ( (x/Lx)^2 + (y/Ly)^2 )

!        Please note that the input vector is supposed DM-global, while
!      the output field is DM-local. This configuration is the most convenient
!      for practical applications in the Aladin code.

!**   Interface.
!     ----------
!        *CALL* *EFILL_ISOTROPIC(KFLEV,KSTART,KEND,KSPEC,P1DG,P2DL,CDSPACE)*

!        Explicit arguments :
!        --------------------
!        KFLEV       -  Number of vertical levels
!        KSTART      -  Starting address for input
!        KEND        -  End address for input
!        KSPEC       -  Streamline length for output
!        P1DG        -  1D global input
!        P2DL        -  2D local output
!        CDSPACE     -  control character to tell the routine if it has to work
!                       in spectral or in gridpoint space

!        Implicit arguments :
!        --------------------
!        miscellanous

!     Method.
!     -------
!        See purpose above

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Claude Fischer and Vincent Guidard *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 03-01-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!                               O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : MYSETB   ,MYSETN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P1DG(KFLEV,KSTART:KEND) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P2DL(KFLEV,KSPEC) 
CHARACTER(LEN=2)  ,INTENT(IN)    :: CDSPACE 

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM),INTENT(IN)    :: KVALUE(YDGEOMETRY%YRDIM%NMSMAX)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMVALUE(YDGEOMETRY%YRDIM%NSPEC2G)
REAL(KIND=JPRB), ALLOCATABLE     :: ZTAB(:,:), ZTABISO(:,:)

REAL(KIND=JPRB) :: ZKSTAR, ZR

INTEGER(KIND=JPIM) :: JM, JN, IK1, IK2, JSP, IN, IM, JLON, JGLG, IR1, IR2, IROF, IGLG,&
 & ISTLON, IENDLON, JGLL, INCR, JLEV  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

#include "fkstar.func.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EFILL_ISOTROPIC',0,ZHOOK_HANDLE)

ASSOCIATE(NDGENL=>YDGEOMETRY%YRDIM%NDGENL, NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NDLON=>YDGEOMETRY%YRDIM%NDLON, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, NSPEC2G=>YDGEOMETRY%YRDIM%NSPEC2G, &
 & NSTA=>YDGEOMETRY%YRMP%NSTA, NONL=>YDGEOMETRY%YRMP%NONL, MYLATS=>YDGEOMETRY%YRMP%MYLATS, &
 & NPTRFLOFF=>YDGEOMETRY%YRMP%NPTRFLOFF, NPTRSV=>YDGEOMETRY%YRMP%NPTRSV, NSPEC2V=>YDGEOMETRY%YRMP%NSPEC2V)
!     ------------------------------------------------------------------

P2DL=0.0_JPRB

IF (CDSPACE == 'SP' .OR. CDSPACE == 'SF') THEN

! spectral isotropic filling

  IF ((KSTART/=0).OR.(KEND/=NSMAX)) &
   & CALL ABOR1(' EFILL_ISOTROPIC: error in dimensioning for case SP ')  

  DO JLEV = 1,KFLEV

    ALLOCATE(ZTAB(0:NMSMAX,0:NSMAX))
    ZTAB=0.0_JPRB
    DO JM=0,NMSMAX
      DO JN=0,NSMAX
        ZKSTAR=SQRT( (REAL(JM,JPRB)/REAL(NMSMAX,JPRB))**2 + (REAL(JN,JPRB)/REAL(NSMAX,JPRB))**2 )*&
         & REAL(NSMAX,JPRB)  
        IK1=INT(ZKSTAR)
        IK2=IK1+1
        IF (IK1<NSMAX) THEN
          ZTAB(JM,JN)=P1DG(JLEV,IK1)+(P1DG(JLEV,IK2)-P1DG(JLEV,IK1))*&
           & (ZKSTAR-REAL(IK1,JPRB))/(REAL(IK2,JPRB)-REAL(IK1,JPRB))  
        ELSEIF (IK1==NSMAX) THEN
          ZTAB(JM,JN)=P1DG(JLEV,IK1)
        ENDIF
      ENDDO
    ENDDO

! pick out the DM-local part
! case SP: copy only first real-real coefficient
! case SF: copy to all coefficients

    IF (CDSPACE == 'SP') THEN
      INCR = 4
    ELSEIF (CDSPACE == 'SF') THEN
      INCR = 1
    ENDIF
    DO JSP=1,NSPEC2V,INCR
      IN=KVALUE(JSP+NPTRSV(MYSETN)-1)
      IM=KMVALUE(JSP+NPTRSV(MYSETN)-1)
      P2DL(JLEV,JSP)=ZTAB(IM,IN)
    ENDDO
    DEALLOCATE(ZTAB)

  ENDDO

ELSEIF (CDSPACE == 'GP') THEN

! gridpoint isotropic filling of lower left quarter

  IF ((KSTART/=1).OR.(KEND/=NDLON)) &
   & CALL ABOR1(' EFILL_ISOTROPIC: error in dimensioning for case GP ')  

  DO JLEV = 1,KFLEV

    ALLOCATE(ZTAB(NDLON/2+1,NDGLG/2+1))
    ZTAB=0.0_JPRB
    DO JLON=1,NDLON/2+1
      DO JGLG=1,NDGLG/2+1
        ZR=SQRT( (REAL(JLON-1,JPRB)/REAL(NDLON/2+1,JPRB))**2 + (REAL(JGLG-1,JPRB)/REAL(NDGLG/2+1,JPRB))**2 )*&
         & REAL(NDLON/2+1,JPRB)  
        IR1=INT(ZR)
        IR2=IR1+1
        IF (IR1<NDLON/2) THEN
          ZTAB(JLON,JGLG)=P1DG(JLEV,IR1+1)+(P1DG(JLEV,IR2+1)-P1DG(JLEV,IR1+1))*&
           & (ZR-REAL(IR1,JPRB))/(REAL(IR2,JPRB)-REAL(IR1,JPRB))  
        ELSEIF (IR1==NDLON/2) THEN
          ZTAB(JLON,JGLG)=P1DG(JLEV,IR1+1)
        ENDIF
      ENDDO
    ENDDO

! apply symmetries to the other 3 quarters

    ALLOCATE(ZTABISO(NDLON,NDGLG))
    ZTABISO=0.0_JPRB
    DO JLON=1,NDLON/2+1
      DO JGLG=1,NDGLG/2+1
        ZTABISO(JLON,JGLG)=ZTAB(JLON,JGLG)
      ENDDO
    ENDDO
    DO JLON=NDLON/2+2,NDLON
      ZTABISO(JLON,1:NDGLG/2+1)=ZTAB(NDLON-JLON+2,1:NDGLG/2+1)
    ENDDO
    DO JGLG=NDGLG/2+2,NDGLG
      ZTABISO(1:NDLON/2+1,JGLG)=ZTAB(1:NDLON/2+1,NDGLG-JGLG+2)
    ENDDO
    DO JGLG=NDGLG/2+2,NDGLG
      DO JLON=NDLON/2+2,NDLON
        ZTABISO(JLON,JGLG)=ZTAB(NDLON-JLON+2,NDGLG-JGLG+2)
      ENDDO
    ENDDO

! pick out the DM-local part

    IROF=1
    DO JGLL=1,NDGENL
      IGLG=MYLATS(JGLL)
      ISTLON=NSTA(NPTRFLOFF+JGLL,MYSETB)
      IENDLON=NSTA(NPTRFLOFF+JGLL,MYSETB)+NONL(NPTRFLOFF+JGLL,MYSETB)-1
      DO JLON=ISTLON,IENDLON
        P2DL(JLEV,IROF)=ZTABISO(JLON,IGLG)
        IROF=IROF+1
      ENDDO
    ENDDO

    DEALLOCATE(ZTAB)
    DEALLOCATE(ZTABISO)

  ENDDO

ELSE

  CALL ABOR1(' EFILL_ISOTROPIC: wrong cdspace or wrong number of arguments ')

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EFILL_ISOTROPIC',1,ZHOOK_HANDLE)
END SUBROUTINE EFILL_ISOTROPIC
