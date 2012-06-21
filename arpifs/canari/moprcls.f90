      SUBROUTINE MOPRCLS(KOBS,KBFL,KBRIL,PRPRO,KPOS,KCOUNT,KNJEC,PFPP)
!-----------------------------------------------------------------------
!  DK MOPRCLS : Modification of the Observed Pressures and Calculation
!  ----------   of the departures
!-----------------------------------------------------------------------
!     INTERFACE
!     ---------
!           CALL MOPRCLS(KOBS,KBFL,KBRIL,PRPRO,KPOS,KCOUNT,KNJEC,PFPP)

!              KOBS   : A GIVEN OBSERVATION
!              KBFL   : body fixed part length
!              KBRIL  : body integer run dependant part length
!              KPOS   : POSITION OF OBS. PARAMETERS IN THE OBS ARRAY
!              KCOUNT : No. of a particular obs. parameter
!              KNJEC  : INJECTION FOR THE PRESSURES
!              PRPRO  : COMBINED OBSERVED PRESSURES
!              PFPP   : POST-PROCESSED VALUES
!-----------------------------------------------------------------------

      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMBDY , ONLY : NCMRBPIO

      IMPLICIT LOGICAL (L)

      REAL    PRPRO(NMXLEN,NMXNVO), PFPP(NMXLEN,NMXNVO), ZFPP(NMXNVO)
      INTEGER KPOS(NMXLEN,NMXNVO), KCOUNT(NMXLEN), KNJEC(NMXLEN,NMXNVO)

      INTEGER JNOB, IPOS, INOB
!-----------------------------------------------------------------------
      DO JNOB = 1, KCOUNT(KOBS)
        IPOS = KPOS(KOBS,JNOB)
        INOB = KNJEC(KOBS,JNOB)
        ZFPP(JNOB) = PFPP(KOBS,INOB)
        IF (.NOT. LECMWF)
     &     ROBSAR(IPOS+KBFL+KBRIL+NCMRBPIO) = LOG(PRPRO(KOBS,INOB))
      ENDDO
      DO JNOB = 1, KCOUNT(KOBS)
        PFPP(KOBS,JNOB) = ZFPP(JNOB)
      ENDDO
!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE MOPRCLS

