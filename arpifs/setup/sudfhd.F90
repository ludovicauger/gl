SUBROUTINE SUDFHD

#include "tsmbkind.h"

USE YOMCST , ONLY : RPI     ,RA
USE YOMDIM , ONLY : NDLON
USE YOMDYN , ONLY : HDFRVOR ,HDFRDIV  ,HDFRT   ,HDFRQ   &
                  &,HDFRO3  ,HDFRSV   ,HDFRSP
USE YOMDFHD , ONLY : RRDXTAU ,RDAMPDIV ,REXPKDX ,REXPQG
USE YOMGEM , ONLY : RNLGINC ,RSTRET
USE YOMLUN , ONLY : NULOUT  ,NULNAM

#ifdef DOC

!**** *SUHDOC*  - Default value of Fourier Horizontal Diffusion Coefficients.

!     Purpose.
!     --------
!     Computes default value of Fourier Horizontal Diffusion Coefficients.
!           PHDFRDIV: - E-folding time for divergence HD.
!           PDFRVOR:  - E-folding time for vorticity HD.
!           PHDFRT:   - E-folding time for temperature HD.
!           PHDFRQ:   - E-folding time for moisture HD.
!           PHDFRO3:  - E-folding time for thermodynamical ozone HD.
!           PHDFRSP:  - E-folding time for passive scalars HD.
!           PHDFRSV:  - E-folding time for surface pressure HD.

!**   Interface.
!     ----------
!        *CALL* *SUDFHD

!        Explicit arguments :
!        --------------------
!        none

!        Implicit arguments :
!        --------------------
!         COMMON YOMCST
!         COMMON YOMDIM
!         COMMON YOMDYN
!         COMMON YOMDFHD
!         COMMON YOMGEM
!         COMMON YOMLUN


!     Externals.
!     ----------
!        none.
!        Called by SUDYN.


!     Author.
!     -------
!        J. PADILLA BARBOSA (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original: March 2001.

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

#include "namdfhd.h"

! Set-up default values

   RRDXTAU=4.46
   RDAMPDIV=4.
   REXPKDX=1.
   REXPQG=0.5

! Modify the default values if exist in namelist

   CALL POSNAM(NULNAM,'NAMDFHD')
   READ (NULNAM,NAMDFHD)

! Obtain the Fourier diffusion coefficients

   HDFRVOR=NINT(RA*_TWO_*RPI/(NDLON*RSTRET*RRDXTAU)&
              &/((-0.5*RNLGINC+1.5)**(1+3.*REXPQG)))

   HDFRDIV=NINT(HDFRVOR/RDAMPDIV)
   HDFRT=HDFRVOR
   HDFRQ=HDFRVOR
   HDFRO3=HDFRVOR
   HDFRSP=HDFRVOR
   HDFRSV=HDFRVOR


   WRITE(UNIT=NULOUT,FMT='(''  RRDXTAU  ='', E14.8)')  RRDXTAU
   WRITE(UNIT=NULOUT,FMT='(''  RDAMPDIV  ='', E14.8)') RDAMPDIV
   WRITE(UNIT=NULOUT,FMT='(''  REXPKDX  ='', E14.8)')  REXPKDX
   WRITE(UNIT=NULOUT,FMT='(''  REXPQG  ='', E14.8)')   REXPQG
   WRITE(UNIT=NULOUT,FMT='(''  HDFRVOR  ='', E14.8)')  HDFRVOR
   WRITE(UNIT=NULOUT,FMT='(''  HDFRDIV  ='', E14.8)')  HDFRDIV
   WRITE(UNIT=NULOUT,FMT='(''  HDFRT  ='', E14.8)')    HDFRT
   WRITE(UNIT=NULOUT,FMT='(''  HDFRQ  ='', E14.8)')    HDFRQ
   WRITE(UNIT=NULOUT,FMT='(''  HDFRO3  ='', E14.8)')   HDFRO3
   WRITE(UNIT=NULOUT,FMT='(''  HDFRSP  ='', E14.8)')   HDFRSP
   WRITE(UNIT=NULOUT,FMT='(''  HDFRSV  ='', E14.8)')   HDFRSV



RETURN
END SUBROUTINE SUDFHD
