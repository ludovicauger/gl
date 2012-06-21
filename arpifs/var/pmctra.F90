SUBROUTINE PMCTRA

!      *PMCTRA*  - Write trajectory array on file. (Used in LPM)

!     Purpose.
!     --------
!           Write trajectory.

!     Interface.
!     ----------
!        *CALL* *PMCTRA*

!        Explicit arguments :       
!        --------------------       

!        Implicit arguments :
!        --------------------
!                               Trajectory arrays SPA3T and SPA2T 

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
!        Yves Bouteloup    *Meteo-France*

!     Modifications.
!     --------------
!        Original : 95-06-01
!        Modification : 96-01-11 Yves Bouteloup (Reordering spectral arrays !)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NSPEC2   ,NS3D     ,NS2D
USE YOMCT0   , ONLY : NSTART   ,NSTOP
USE YOMNMIA  , ONLY : NITNMI
USE YOMLAP   , ONLY : NSPINDX
USE YOMPM3A  , ONLY : CCFILE
USE TRAJECTORY, ONLY: get_traj_spec

IMPLICIT NONE

REAL_B :: ZSP3(NFLSUR,NSEFRE,NS3D,NSTART-NITNMI:NSTOP)
REAL_B :: ZSP2(       NSEFRE,NS2D,NSTART-NITNMI:NSTOP)
REAL_B :: ZSPA3(NFLSUR,NSPEC2,NS3D)
REAL_B :: ZSPA2(       NSPEC2,NS2D)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JSP, JSTEP, JVAR

!         Open file

OPEN(UNIT=45,FILE=CCFILE(1),FORM='UNFORMATTED')

!         Reorder spectral arrays

DO JSTEP=NSTART-NITNMI,NSTOP
  CALL get_traj_spec(ZSPA3,ZSPA2,jstep)

  DO JLEV=1,NFLSUR
    DO JVAR=1,NS3D
      DO JSP=1,NSEFRE
        ZSP3(JLEV,JSP,JVAR,JSTEP)=ZSPA3(JLEV,NSPINDX(JSP),JVAR)
      ENDDO
    ENDDO
  ENDDO

  DO JVAR=1,NS2D
    DO JSP=1,NSEFRE
      ZSP2(JSP,JVAR,JSTEP)=ZSPA2(NSPINDX(JSP),JVAR)
    ENDDO
  ENDDO
ENDDO

!         Write trajectory fields

WRITE(45) ZSP3

WRITE(45) ZSP2

!         Close file                            

CLOSE(45)
STOP
END SUBROUTINE PMCTRA
