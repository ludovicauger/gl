SUBROUTINE FMULTAD(KFLEV,KSMAX,KSPEC2,KM,ZFPLUS,ZFMINUS,SPECIN,SPECOUT)

!     PURPOSE.
!     --------
!     Multiply spectral data by Coriolis matrix

!     Author : M.Cullen ECMWF May 99
!     Modification :
!              O.Spaniel    : 03-04-15 cleaning-ordering of declaration
!     ------ 

#include "tsmbkind.h"


!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER_M JLEV,JSP,KFLEV,KSMAX,KSPEC2,KM,IRSP,IMSP,JN,JLEN
REAL_B SPECIN(KFLEV,KSPEC2),SPECOUT(KFLEV,KSPEC2)
REAL_B ZFPLUS (0:KSMAX+1)
REAL_B ZFMINUS(0:KSMAX+1)

!     ------------------------------------------------------------------

SPECOUT(:,:)=0.
JLEN=KSMAX-KM+1


DO JLEV=1,KFLEV

! Multiply spectral data by F

  DO JSP=2,JLEN
    IRSP=JSP
    IMSP=IRSP+JLEN
    JN=KM+JSP-1
    SPECOUT(JLEV,IRSP)=SPECOUT(JLEV,IRSP)&
     &                     + ZFPLUS(JN-1)*SPECIN(JLEV,IRSP-1)
    SPECOUT(JLEV,IMSP)=SPECOUT(JLEV,IMSP)&
     &                     + ZFPLUS(JN-1)*SPECIN(JLEV,IMSP-1)
  ENDDO
  DO JSP=1,JLEN-1
    IRSP=JSP
    IMSP=IRSP+JLEN
    JN=KM+JSP-1
    SPECOUT(JLEV,IRSP)=SPECOUT(JLEV,IRSP)&
     &                     + ZFMINUS(JN+1)*SPECIN(JLEV,IRSP+1)
    SPECOUT(JLEV,IMSP)=SPECOUT(JLEV,IMSP)&
     &                     + ZFMINUS(JN+1)*SPECIN(JLEV,IMSP+1)
  ENDDO

ENDDO

!     ------------------------------------------------------------------
 
RETURN
END SUBROUTINE FMULTAD
