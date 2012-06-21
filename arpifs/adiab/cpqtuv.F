      SUBROUTINE CPQTUV ( KPROMA, KSTART, KPROF, KFLEV, PDT,
!  Variables 2D Input
     &           PTT9 ,PQT9 ,PUT9 ,PVT9 ,PLT9 ,PIT9 ,PAT9 ,PO3T9,
!  Variables 2D In/Out
     &           PTT1 ,PQT1 ,PUT1 ,PVT1 ,PLT1 ,PIT1 ,PAT1 ,PO3T1)

!     ------------------------------------------------------------------
!     Update Temperature, Humidity and Wind
!     ------------------------------------------------------------------

!     INPUTS
!     ------
!       KPROMA : Horisontal dimension
!       KSTART : Start point
!       KPROF  : End point
!       KFLEV  : Number of levels
!       PDT    : Timestep for physics

!     OUTPUTS
!     -------



      USE YOMDIM   , ONLY : LGPL     ,LGPI     ,LGPA     ,LGPO3

      IMPLICIT LOGICAL(L)


      REAL PTT9(KPROMA,KFLEV) , PQT9(KPROMA,KFLEV),
     & PUT9(KPROMA,KFLEV) , PVT9(KPROMA,KFLEV),
     & PLT9(KPROMA,KFLEV) , PIT9(KPROMA,KFLEV),
     & PAT9(KPROMA,KFLEV) , PO3T9(KPROMA,KFLEV)
      REAL PTT1(KPROMA,KFLEV) , PQT1(KPROMA,KFLEV),
     & PUT1(KPROMA,KFLEV) , PVT1(KPROMA,KFLEV),
     & PLT1(KPROMA,KFLEV) , PIT1(KPROMA,KFLEV),
     & PAT1(KPROMA,KFLEV) , PO3T1(KPROMA,KFLEV)

!  ------------------------------------------------------------

!*     1.    TIME STEPPING
!            -------------

      DO JLEV = 1, KFLEV
        DO JROF = KSTART, KPROF
          PUT1(JROF,JLEV) = PUT9(JROF,JLEV) + PDT * PUT1(JROF,JLEV)
          PVT1(JROF,JLEV) = PVT9(JROF,JLEV) + PDT * PVT1(JROF,JLEV)
          PQT1(JROF,JLEV) = PQT9(JROF,JLEV) + PDT * PQT1(JROF,JLEV)
          PTT1(JROF,JLEV) = PTT9(JROF,JLEV) + PDT * PTT1(JROF,JLEV)
          IF(LGPL) THEN
            PLT1(JROF,JLEV) = PLT9(JROF,JLEV) + PDT * PLT1(JROF,JLEV)
          ENDIF   
          IF(LGPI) THEN
            PIT1(JROF,JLEV) = PIT9(JROF,JLEV) + PDT * PIT1(JROF,JLEV)
          ENDIF   
          IF(LGPA) THEN
            PAT1(JROF,JLEV) = PAT9(JROF,JLEV) + PDT * PAT1(JROF,JLEV)
          ENDIF   
          IF(LGPO3) THEN
            PO3T1(JROF,JLEV)= PO3T9(JROF,JLEV) + PDT*PO3T1(JROF,JLEV)
          ENDIF 
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CPQTUV

