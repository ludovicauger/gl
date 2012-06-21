      SUBROUTINE FPREAD(KPROCNR,KFLDFPB,PB1A)


      USE YOMCT0   , ONLY : NPROCA   ,NPROCB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NFPSTA   ,NFPOFF   ,
     &            NFPRSTLAT,NFPRSTLON,NFPRECVNUM,NAFPB1   ,NFRSTLOFF
      USE YOMTAG   , ONLY : MTAGSLAG
      USE YOMMPI   , ONLY : MREALT
      USE YOMGEM   , ONLY : NLOENG

#ifdef DOC
!****-------------------------------------------------------------------
!**** *FPREAD* - Interpolation buffer communication.
!                Called only if distributed memory.
!                Computations are DM-local with communications
!                 between processors.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *FPREAD

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KPROCNR    : processor id counter.
!          KFLDFPB    : number of fields in interpolation buffer.

!        OUTPUT: 
!          PB1A       : interpolation buffer.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      MPE_RECV.
!      Is called by SCAN2MSM/DM, CPCLIMO.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!        K. YESSAD (MARCH 1997), after routine SLREAD.

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KPROCNR,KFLDFPB
      REAL,INTENT(OUT) :: PB1A(NAFPB1,KFLDFPB,1)

!     LOCAL:
      REAL ZSENDBUF(NAFPB1*KFLDFPB)

!     Select processor id of the potential receiver.
!     Determine the number of grid columns to receive from this processor,
!     this can potentially be zero, in that case this routine does nothing. 

      ISENDER=MOD(MYPROC-KPROCNR-1+NPROCA*NPROCB,NPROCA*NPROCB)+1
      INRECV=(NFPRECVNUM(ISENDER+1)-NFPRECVNUM(ISENDER))*KFLDFPB

      IF (INRECV.GT.0) THEN

        IRECVTAG=MTAGSLAG+MYPROC
        CALL MPE_RECV(ZSENDBUF,INRECV,MREALT,NPRCIDS(ISENDER),IRECVTAG,0
     &                ,0,0,IRLEN,IRSEND,IRTYPE,IERR)
        IF (INRECV.NE.IRLEN) THEN
          WRITE(NULOUT,*) ' FPREAD ERROR ',MYPROC,ISENDER,INRECV,IRLEN
          CALL ABOR1('FPREAD: INCORRECT LENGTH MESSAGES RECEIVED')
        ENDIF

!       Extract communication buffer data and place in right position of PB1A.
!       Polar mimics are handled by the routine slextpol.F 

        DO JJP=NFPRECVNUM(ISENDER),NFPRECVNUM(ISENDER+1)-1
          IRLATG=NFPRSTLAT(JJP)
          IRLAT=IRLATG-NFRSTLOFF
          IPT=MOD(NFPRSTLON(JJP)-NFPSTA(IRLAT)+NLOENG(IRLATG),
     &            NLOENG(IRLATG))+NFPOFF(IRLAT)+1
          DO JFLD=1,KFLDFPB
            PB1A(IPT,JFLD,1)=ZSENDBUF(((JJP-NFPRECVNUM(ISENDER)+1)-1)*
     &                           KFLDFPB+JFLD)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPREAD
