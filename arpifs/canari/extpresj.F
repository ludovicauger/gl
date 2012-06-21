      SUBROUTINE EXTPRESJ(KOBS,PRPO,KCOUNT,PRPRO,KCOUNTR,KNJEC)

!**** EXTRACT - COMBINE OBSERVED PRESSURES LEVELS

!     P. MOLL      CNRM/GMAP       22-09-92

!     PURPOSE
!     -------

!        EXTPRESJ COMBINE PRESSURES FROM SEVERAL PRPO RESULT OF EXTPRES

!**   INTERFACE
!     ---------

!        CALL EXTPRESJ(KOBS,PRPO,KCOUNT,PRPRO,KCOUNTR,KNJEC)
!           KOBS   : NUMBER OF THE OBS
!           PRPO    : OBSERVED PRESSURES
!           KCOUNT : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           PRPRO   : OBSERVED PRESSURES COMBINED
!           KCOUNTR: COUNTER FOR THE TOTAL OBS. PARAMETER
!           KNJEC  : INJECTION (PRPO --> PRPRO)


!**   METHOD
!     ------


!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMCMA   , ONLY : NMXNVO

      IMPLICIT LOGICAL(L)


      REAL    PRPO(NMXLEN,NMXNVO), PRPRO(NMXLEN,NMXNVO)
      INTEGER KCOUNT(NMXLEN),KCOUNTR(NMXLEN),KNJEC(NMXLEN,NMXNVO)
!*
!     ------------------------------------------------------------------

!           1.    COMBINE PRESSURES
!                 -----------------


      IF (KCOUNT(KOBS).EQ.0) RETURN

      DO JW1=1,KCOUNT(KOBS)
        DO JW2=1,KCOUNTR(KOBS)
          IF(ABS(PRPO(KOBS,JW1)-PRPRO(KOBS,JW2)).LT.1.E-5)THEN
            KNJEC(KOBS,JW1)=JW2
            GOTO 101
          ENDIF
        ENDDO
        KCOUNTR(KOBS)=KCOUNTR(KOBS)+1
        PRPRO(KOBS,KCOUNTR(KOBS))=PRPO(KOBS,JW1)
        KNJEC(KOBS,JW1)=KCOUNTR(KOBS)
  101   continue
      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE EXTPRESJ
