      SUBROUTINE MOPRCLS(KOBS,KBFL,KBRIL,PRPRO,KPOS,KCOUNT,KNJEC,PRESO,
     &                   KCHECK,KSET,LDVARIAT,KCONT,PDEP,PSTDEV,PFPP)
!-----------------------------------------------------------------------
!  DK MOPRCLS : Modification of the Observed Pressures and Calculation
!  ----------   of the departures
!  author       : P.MOLL CNRM/GMAP 09-92
!  modification : Ph. Caille  03/96
!-----------------------------------------------------------------------
!     INTERFACE
!     ---------
!           CALL MOPRCLS(KOBS,KBFL,KBRIL,PRPRO,KPOS,KCOUNT,KNJEC,PRESO,
!    s                   KCHECK,KSET,LDVARIAT,KCONT,PDEP,PSTDEV,PFPP)

!              KOBS   : A GIVEN OBSERVATION
!              KBFL   : body fixed part length
!              KBRIL  : body integer run dependant part length
!              KPOS   : POSITION OF OBS. PARAMETERS IN THE OBS ARRAY
!              KCOUNT : No. of a particular obs. parameter
!              PFPP   : POST-PROCESSED VALUES
!              PRPRO  : COMBINED OBSERVED PRESSURES
!              KNJEC  : INJECTION FOR THE PRESSURES
!-----------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMBDY , ONLY : NCMVAR   ,NCMRBPIO
      USE QALBAR   , ONLY : NRESECR

      IMPLICIT LOGICAL(L)


      REAL    PRPRO(NMXLEN,NMXNVO), PFPP(NMXLEN,NMXNVO)
      INTEGER KPOS(NMXLEN,NMXNVO), KCOUNT(NMXLEN), KNJEC(NMXLEN,NMXNVO)

!-----------------------------------------------------------------------
!  - 1 - Modification of the observed pressures
!        --------------------------------------


      ICMXXX = NRESECR

      DO JNOB = 1 , KCOUNT(KOBS)
        IPOS = KPOS(KOBS,JNOB)
        INOB = KNJEC(KOBS,JNOB)
!        ROBSAR(IPOS+NCMPPP) = LOG(PRPRO(KOBS,INOB))
        ROBSAR(IPOS+KBFL+KBRIL+NCMRBPIO) = LOG(PRPRO(KOBS,INOB))
        ROBSAR(IPOS+ICMXXX) = ROBSAR(IPOS+NCMVAR) - PFPP(KOBS,INOB)
      ENDDO

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE MOPRCLS

