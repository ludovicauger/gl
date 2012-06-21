      SUBROUTINE SUTRDIR(CDCONF,KVAR,KFIELD,KFLEN)

!**** *sutrdir * - initialise data structures for transposition
!                   of grid point data from column structure to
!                   latitudinal

!     Purpose.
!     --------
!        To initialise KFIELD and KVAR data structures used to drive
!        calls to TRGTOL for specific work configurations.


!**   Interface.
!     ----------
!        *call* *sutrdir

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen 94-02-14

!     Modifications.
!     --------------

!        G.Mozdzynski 95-06-19  Make more flexible to permit other
!                               work configurations.

      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NFAUX
      USE YOMCT0   , ONLY : NPRTRV
      USE YOMPPW   , ONLY : NFPP3E   ,NFMP3E
      USE YOMMP    , ONLY : NUMLL    ,NPTRLL   ,NPSURF

      IMPLICIT LOGICAL (L)

      CHARACTER*1 CDCONF
      INTEGER KFIELD(2,KFLEN,NPRTRV)
      INTEGER KVAR(NPRTRV)

      do jrocb=1,NPRTRV

! Initialize the tables to simplify transposition routines
        do j=1,kflen
          kfield(1,j,jrocb)=999
          kfield(2,j,jrocb)=-999
        enddo

        iflev =numll(jrocb)
        IPTR=NPTRLL(jrocb)
        ivar=1

        IF (CDCONF.NE.'0') THEN


!      U
          if( iflev.ge.1 )then
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr+iflev-1
            ivar=ivar+1
          endif
          IPTR=IPTR+NFLEVG

!      V
          if( iflev.ge.1 )then
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr+iflev-1
            ivar=ivar+1
          endif
          IPTR=IPTR+NFLEVG

!      SURFACE PRESSURE
          IF(NPSURF(jrocb).EQ.1) THEN
            IPTR=IPTR-NPTRLL(jrocb)+1
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr
            ivar=ivar+1
            IPTR=IPTR+NPTRLL(jrocb)-1
          ENDIF
          IPTR=IPTR+1

!      THERMODYNAMIC VARIABLES
          do JV=1,NFTHER
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG
          enddo

!      PASSIVE SCALARS.
          do JV=1,NFPASS
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG
          enddo


!      AUXILLARY VARIABLES.
          LLA=CDCONF.EQ.'A' .OR. CDCONF.EQ.'T'
          LLB=CDCONF.EQ.'B'
          LLC=CDCONF.EQ.'C'

          IF(LLA)THEN
            IVARS=NFAUX
          ELSEIF(LLB)THEN
            IVARS=NFPP3E
          ELSEIF(LLC)THEN
            IVARS=NFMP3E
          ELSE
            IVARS=0
            CALL ABOR1(' SUTRDIR : UNKNOWN CONFIGURATION ')
          ENDIF
          do JV=1,IVARS
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG
          enddo

        ENDIF


! Update number of variables to be transposed by trgtol

        kvar(jrocb)=ivar-1

        if( ivar-1.gt.kflen )then
          call abor1(' sutrdir : insufficient space in kfield')
        endif

      enddo

      return
      END SUBROUTINE SUTRDIR
