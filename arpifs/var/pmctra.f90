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


      USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NSTART   ,NSTOP
      USE YOMNMIA  , ONLY : NITNMI
      USE YOMSPT   , ONLY : SPECTRAJ
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMPM3A  , ONLY : CCFILE
      USE YOMVWRK  , ONLY : NPCKFTR  ,NEXPBTR

      IMPLICIT LOGICAL(L)


      REAL ZSP3(NFLSUR,NSEFRE,NS3D,NSTART-NITNMI:NSTOP)
      REAL ZSP2(       NSEFRE,NS2D,NSTART-NITNMI:NSTOP)
      REAL,ALLOCATABLE :: ZSPECBUF(:)
      REAL ZSPA3(NFLSUR,NSPEC2,NS3D)
      REAL ZSPA2(       NSPEC2,NS2D)

      INTERFACE
#include "emptb.h"
      END INTERFACE

      ALLOCATE (ZSPECBUF(SIZE(SPA3)+SIZE(SPA2)))
!         Open file

      OPEN(UNIT=45,FILE=CCFILE(1),FORM='UNFORMATTED')

!         Reorder spectral arrays

      DO JSTEP=NSTART-NITNMI,NSTOP
        IS3 = SIZE(ZSPA3)
        IS2 = SIZE(ZSPA2)
        IS  = IS2+IS3
        ISTA = 1
        CALL EMPTB(IS,ZSPECBUF,SPECTRAJ(:,JSTEP,1),
     &   IS,ISTA,NPCKFTR,NEXPBTR)
        ZSPA3(:,:,:) = RESHAPE(ZSPECBUF(1:IS3),SHAPE(ZSPA3))
        ZSPA2(:,:) = RESHAPE(ZSPECBUF(IS3+1:IS),SHAPE(ZSPA2))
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
      DEALLOCATE (ZSPECBUF)
      STOP
      END SUBROUTINE PMCTRA
