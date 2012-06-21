      SUBROUTINE GPRT(LDSPRT,KPROMA,KSTART,KEND,KLEV,PRD,PRV,PR,
     &                PT,PTL,PTM,PQL,PQM,PRT,PRTL,PRTM)

!*    *GPRT* 

!     Purpose
!     -------  To calculate RT and its derivates 
!     Interface
!     ---------


!     Explicit arguments
!     ------------------
!     Input:
!    -------
!              LDSPRT   : .TRUE. if PTL and PTM already contain
!                         the derivatives of 'TV')
!              KPROMA   : Horizontal dimension
!              KSTART   : Start index
!              KEND     : End index
!              KLEV     : number of levels
!              PRD      : Rd
!              PRV      : Rv
!              PR       : R
!              PT       : T
!              PTL ,PTM : Horizontal derivatives of T
!              PQL, PQM : Horizontal derivatives of q
!     Output:
!    --------
!              PRT       : RT
!              PRTL,PRTM : Horizontal derivatives of RT

!     Author
!     ------
!           J.Boutahar *MAROC-METEO*
!     Modifications
!     -------------
!           Original: 97/06/06

!----------------------------------------------------------

      LOGICAL, INTENT(IN) :: LDSPRT
      REAL, INTENT(IN) :: PT (KPROMA,KLEV), PR (KPROMA,KLEV)
      REAL, INTENT(IN) :: PTL(KPROMA,KLEV), PTM(KPROMA,KLEV)
      REAL, INTENT(IN) :: PQL(KPROMA,KLEV), PQM(KPROMA,KLEV)
      REAL, INTENT(OUT) :: PRT (KPROMA,KLEV)
      REAL, INTENT(OUT) :: PRTL(KPROMA,KLEV),PRTM(KPROMA,KLEV)

!---------------------------------------------------------------
!*       1. Compute RT and its derivatives


      DO JLEV=1,KLEV
        DO JLH=KSTART,KEND
          PRT(JLH,JLEV)=PR(JLH,JLEV)*PT(JLH,JLEV)
          IF (LDSPRT) THEN
            PRTL(JLH,JLEV)=PRD*PTL(JLH,JLEV)
            PRTM(JLH,JLEV)=PRD*PTM(JLH,JLEV)
          ELSE
            PRTL(JLH,JLEV)=(PRV-PRD)*PT(JLH,JLEV)*PQL(JLH,JLEV)
     &       +PR(JLH,JLEV)*PTL(JLH,JLEV)
            PRTM(JLH,JLEV)=(PRV-PRD)*PT(JLH,JLEV)*PQM(JLH,JLEV)
     &       +PR(JLH,JLEV)*PTM(JLH,JLEV)
          ENDIF
        ENDDO
      ENDDO



      RETURN
      END SUBROUTINE GPRT
