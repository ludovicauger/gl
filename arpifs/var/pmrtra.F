      SUBROUTINE PMRTRA(KT,KLON,KGL,POROG,PSOL,PTF,PTG,PQ)


!      *PMRTRA*  - Read some fields in the trajectory for LPM.

!     Purpose.
!     --------
!           Read trajectory.

!     Interface.
!     ----------
!        *CALL* *PMRTRA(KT,KLON,KGL,POROG,PSOL,PTF)*

!        Explicit arguments :       KT          : Time coordinate   (input)
!        --------------------       KLON  KGL   : Space coordinate  (input)
!                                   POROG       : Surface geopotent (output)
!                                   PSOL        : Surface pressure  (output)
!                                   PTF(0:NFLEV): Temperature       (output)

!        Implicit arguments :
!        --------------------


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
!        Original : 94-09-30
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!                   95-12-25 Y.Bouteloup Use of Geopotentiel 
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEV    ,NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NTSPL
      USE YOMDYN   , ONLY : NLOSP
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMSPT   , ONLY : SPECTRAJ
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMGC    , ONLY : OROG
      USE YOMPM3A  , ONLY : MPARAM
      USE YOMVWRK  , ONLY : NPCKFTR  ,NEXPBTR

      IMPLICIT LOGICAL(L)


      REAL PTF(0:NFLEV),ZSPEC(NSPEC2),ZREEL(NBDYSZ)
      REAL PTG(0:NFLEV),PQ(NFLEV)
      REAL,ALLOCATABLE :: ZSPECBUF(:)
      REAL ZSPA3(NFLSUR,NSPEC2,NS3D)
      REAL ZSPA2(       NSPEC2,NS2D)

      INTERFACE
#include "emptb.h"
      END INTERFACE

      ALLOCATE (ZSPECBUF(SIZE(SPA3)+SIZE(SPA2)))
      IS3 = SIZE(ZSPA3)
      IS2 = SIZE(ZSPA2)
      IS  = IS2+IS3
      ISTA = 1
      CALL EMPTB(IS,ZSPECBUF,SPECTRAJ(:,KT,NTSPL),
     & IS,ISTA,NPCKFTR,NEXPBTR)
      ZSPA3(:,:,:) = RESHAPE(ZSPECBUF(1:IS3),SHAPE(ZSPA3))
      ZSPA2(:,:) = RESHAPE(ZSPECBUF(IS3+1:IS),SHAPE(ZSPA2))

      IROF=KLON+NSTAGP(KGL)
      DO JLEV=1,NFLEV
        IF (MPARAM.EQ.130 )THEN
          DO JSE=1,NSPEC2
            ZSPEC(JSE)=ZSPA3(JLEV,JSE,3)
          ENDDO  
          CALL SPEREESM(1,1,ZSPEC,ZREEL)
          PTF(JLEV)=ZREEL(IROF)
          PTG(JLEV)=ZREEL(IROF)
        ELSEIF (MPARAM.EQ.129) THEN
          DO JSE=1,NSPEC2
            ZSPEC (JSE)=ZSPA3(JLEV,JSE,1)
          ENDDO  
          CALL SPEREESM(1,1,ZSPEC,ZREEL)
          PTF(JLEV)=ZREEL(IROF)
          DO JSE=1,NSPEC2  
            ZSPEC(JSE)=ZSPA3(JLEV,JSE,3)
          ENDDO  
          CALL SPEREESM(1,1,ZSPEC,ZREEL)
          PTG(JLEV)=ZREEL(IROF)
        ELSE
          WRITE(0,*) 'MPARAM Improper : ',MPARAM
          STOP
        ENDIF 
        DO JSE=1,NSPEC2
          ZSPEC(JSE)=ZSPA3(JLEV,JSE,4)
        ENDDO
        CALL SPEREESM(1,1,ZSPEC,ZREEL)
        PQ(JLEV)=ZREEL(IROF)       
      ENDDO

      DO JSE=1,NSPEC2
        ZSPEC(JSE)=ZSPA2(JSE,1)
      ENDDO
      CALL SPEREESM(1,1,ZSPEC,ZREEL)
      IF (NLOSP.EQ.0) THEN
        PSOL=EXP(ZREEL(KLON+NSTAGP(KGL)))
      ELSE   
        PSOL=ZREEL(KLON+NSTAGP(KGL))
      ENDIF   

      POROG=OROG(KLON+NSTAGP(KGL))
      DEALLOCATE (ZSPECBUF)

      RETURN
      END SUBROUTINE PMRTRA
