      SUBROUTINE FPWRIT(KROC,KFLDFPB,PB1A)


      USE YOMCT0   , ONLY : NPROCA   ,NPROCB
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NFPSTA   ,NFPOFF   ,
     &            NFPSTLAT ,NFPSTLON ,NFPSENDNUM,NAFPB1   ,NFRSTLOFF
      USE YOMTAG   , ONLY : MTAGSLAG
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC
!****-------------------------------------------------------------------
!**** *FPWRIT* - Interpolation buffer communication.
!                Called only if distributed memory.
!                Computations are DM-local with communications
!                 between processors.
!                Coded only for LRPOLE=.F., but for any value of NDGSUR.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *FPWRIT

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KROC       : processor number.
!          KFLDFPB    : number of fields in interpolation buffer.
!          PB1A       : interpolation buffer.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      MPE_SEND.
!      Is called by SCAN2MSM/DM, CPCLIMO.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS.
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!        K. YESSAD (MARCH 1997), after routine SLWRIT.

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KROC,KFLDFPB
      REAL,INTENT(IN) :: PB1A(NAFPB1,KFLDFPB,1)

!     LOCAL:
      REAL ZSENDBUF(NAFPB1*KFLDFPB)

!     Copy data to be send to a processor into ZSENDBUF and send.
!     Check if data must be send to processor IRECV.

      IRECV=MOD(KROC+MYPROC-1,NPROCA*NPROCB)+1
      INSEND=(NFPSENDNUM(IRECV+1)-NFPSENDNUM(IRECV))*KFLDFPB

      IF(INSEND.GT.0) THEN

        ISET=1
        DO JNUM=NFPSENDNUM(IRECV),NFPSENDNUM(IRECV+1)-1

!           If the requested point is on a polar mimic latitude, the data is
!           extracted from a latitude within the real range 1 to NDGLG (IFPAT).

          LLNOR=(NFPSTLAT(JNUM).GE.NDGSAG).AND.(NFPSTLAT(JNUM).LE.0)
          LLSUD=(NFPSTLAT(JNUM).GE.NDGLG+1)
     &     .AND.(NFPSTLAT(JNUM).LE.NDGENG) 
          IF (LLNOR) THEN
            IFPAT=(1-NFPSTLAT(JNUM))-NFRSTLOFF
          ELSEIF (LLSUD) THEN
            IFPAT=(2*NDGLG+1-NFPSTLAT(JNUM))-NFRSTLOFF
          ELSE
            IFPAT=NFPSTLAT(JNUM)-NFRSTLOFF
          ENDIF

          ICOPY=NFPOFF(IFPAT)+NFPSTLON(JNUM)-NFPSTA(IFPAT)
          DO JFLD=1,KFLDFPB
            ZSENDBUF(ISET)=PB1A(ICOPY+1,JFLD,1)
            ISET=ISET+1
          ENDDO

        ENDDO

        IF(ISET-1.GT.NAFPB1*KFLDFPB) THEN
          WRITE(NULOUT,*) ' FPWRIT ERROR INCORRECT BUFFER SIZE ',ISET,
     &     NAFPB1*KFLDFPB,' FROM ',MYPROC,' TO ',IRECV
          CALL ABOR1('FPWRIT: INCORRECT BUFFER SIZE')
        ENDIF

        ITYPE=MTAGSLAG+IRECV
        CALL MPE_SEND(ZSENDBUF,INSEND,MREALT,NPRCIDS(IRECV),ITYPE,0,0,
     &   0,IERR)

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPWRIT
