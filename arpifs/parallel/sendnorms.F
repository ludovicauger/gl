      SUBROUTINE SENDNORMS(PVNORM,PDNORM,PTHERN,PPNORM,PENORM,KMSTR)

!**** *SENDNORMS*  Send local contribution for global spectral energy 
!                  calculations to the io master PE


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SENDNORMS(...)*

!        Explicit arguments : 
!        -------------------- 
!         PVNORM,PDNORM,PTHERN,PPNORM,PENORM - local norms to be sent
!         KMSTR  - iomaster 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND  -  Communication Interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-05-05 
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NUMP
      USE YOMMP    , ONLY : NPRCIDS  ,NPSP
      USE YOMTAG   , ONLY : MTAGNORMS
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL, INTENT(IN) ::  PVNORM(NFLEVL,0:NUMP), PDNORM(NFLEVL,0:NUMP)
      REAL, INTENT(IN) ::  PENORM(NFLEVL,0:NUMP), PPNORM(0:NUMP) 
      REAL, INTENT(IN) ::  PTHERN(NFLEVL,0:NUMP,NFTHER)
      INTEGER, INTENT(IN) ::  KMSTR

      REAL ZBUF(NUMP*(3*NFLEVL+NFTHER*NFLEVL+NPSP))

!  Copy data into communication buffer

      IBUFLEN=SIZE(ZBUF)
      I=0
      DO JMLOC=1,NUMP
        DO JL=1,NFLEVL
          I=I+1
          ZBUF(I)=PVNORM(JL,JMLOC)
          I=I+1
          ZBUF(I)=PDNORM(JL,JMLOC)
          I=I+1
          ZBUF(I)=PENORM(JL,JMLOC)
        ENDDO
      ENDDO
      DO JVAR=1,NFTHER
        DO JMLOC=1,NUMP
          DO JL=1,NFLEVL
            I=I+1
            ZBUF(I)=PTHERN(JL,JMLOC,JVAR)
          ENDDO
        ENDDO
      ENDDO
      DO JMLOC=1,NUMP
        I=I+1
        ZBUF(I)=PPNORM(JMLOC)
      ENDDO

!      Send the local data to the iomaster 

      ITAG=MTAGNORMS
      IF (I.GT.0) THEN
        CALL MPE_SEND(ZBUF,IBUFLEN,MREALT,NPRCIDS(KMSTR),ITAG,0,0,0,
     &   IERR)
        IF (IERR.LT.0) CALL ABOR1(' SENDNORMS : ERROR IN MPE_SEND')
      ENDIF

      RETURN
      END SUBROUTINE SENDNORMS
