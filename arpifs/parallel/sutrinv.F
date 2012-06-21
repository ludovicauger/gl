      SUBROUTINE SUTRINV(CDCONF,KVAR,KFIELD,KFLEN,LDDERR,LDOROG)

!**** *sutrinv * - initialise data structures for transposition
!                   of grid point data from latitudinal structure to
!                   column

!     Purpose.
!     --------
!        To initialise KFIELD and KVAR data structures used to drive
!        calls to TRLTOG for specific work configurations.


!**   Interface.
!     ----------
!        *call* *sutrinv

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

!        G.Mozdzynski 95-06-20  Make more flexible to permit other
!                               work configurations.

      USE YOMCT0   , ONLY : NPROCB
      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,LVOR     ,
     &            LGRAQ    ,LADER    ,LUVDER
      USE YOMMP    , ONLY : NUMLL    ,NPTRLL   ,NPSURF

      IMPLICIT LOGICAL (L)

      CHARACTER*1 CDCONF
      INTEGER KFIELD(2,KFLEN,NPROCB)
      INTEGER KVAR(NPROCB)

      do jrocb=1,nprocb

! Initialize the tables to simplify transposition routines
        do j=1,kflen
          kfield(1,j,jrocb)=999
          kfield(2,j,jrocb)=-999
        enddo

        iflev = numll(jrocb)
        IPTR=NPTRLL(jrocb)
        ivar=1

        IF (CDCONF.NE.'0') THEN


!*       1.1      VORTICITY
          IF(LVOR.AND.LADER.AND.LDDERR) THEN
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG
          ENDIF

!*       1.2      DIVERGENCE
          IF(LADER.AND.LDDERR) THEN
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG
          ENDIF

!*       1.3      U
          if( iflev.ge.1 )then
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr+iflev-1
            ivar=ivar+1
          endif
          IPTR=IPTR+NFLEVG

!*       1.4      V
          if( iflev.ge.1 )then
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr+iflev-1
            ivar=ivar+1
          endif
          IPTR=IPTR+NFLEVG

!*       1.5      SURFACE PRESSURE
          IF(NPSURF(jrocb).EQ.1) THEN
            IPTR=IPTR-NPTRLL(jrocb)+1
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr
            ivar=ivar+1
            IPTR=IPTR+NPTRLL(jrocb)-1
          ENDIF
          IPTR=IPTR+1

!*       1.6      PASSIVE SCALARS.
          do JV=1,NFPASS
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG
          enddo

!*       1.7      THERMODYNAMIC VARIABLES
          do JV=1,NFTHER
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG
          enddo

!*       1.8   OROGRAPHY
          IF(LDOROG)THEN
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr
            ivar=ivar+1
            IPTR=IPTR+1
          ENDIF

!     ------------------------------------------------------------------

!*       3.    NORTH-SOUTH DERIVATIVES.
!              ------------------------

          IF(LADER.AND.LDDERR) THEN

!*       3.1      SURFACE PRESSURE
            IF(NPSURF(jrocb).EQ.1) THEN
              IPTR=IPTR-NPTRLL(jrocb)+1
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr
              ivar=ivar+1
              IPTR=IPTR+NPTRLL(jrocb)-1
            ENDIF
            IPTR=IPTR+1

!*       3.2      PASSIV SCALARS
            do JV=1,NFPASS
              if( iflev.ge.1 )then
                kfield(1,ivar,jrocb)=iptr
                kfield(2,ivar,jrocb)=iptr+iflev-1
                ivar=ivar+1
              endif
              IPTR=IPTR+NFLEVG
            enddo

!*       3.3      THERMODYNAMIC VARIABLES
            IF(LGRAQ) THEN
              IFTHER=NFTHER
            ELSE
              IFTHER=MIN(1,NFTHER)
            ENDIF
            do JV=1,IFTHER
              if( iflev.ge.1 )then
                kfield(1,ivar,jrocb)=iptr
                kfield(2,ivar,jrocb)=iptr+iflev-1
                ivar=ivar+1
              endif
              IPTR=IPTR+NFLEVG
            enddo

          ENDIF

!*       3.4   OROGRAPHY
          IF(LDOROG)THEN
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr
            ivar=ivar+1
            IPTR=IPTR+1
          ENDIF

!     ------------------------------------------------------------------

!*       2.    EAST-WEST DERIVATIVES.
!              ----------------------

          IF(LUVDER.AND.LDDERR) THEN

!*       2.1      U
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG

!*       2.2      V
            if( iflev.ge.1 )then
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr+iflev-1
              ivar=ivar+1
            endif
            IPTR=IPTR+NFLEVG

          ENDIF

          IF(LADER.AND.LDDERR) THEN

!*       2.3      SURFACE PRESSURE
            IF(NPSURF(jrocb).EQ.1) THEN
              IPTR=IPTR-NPTRLL(jrocb)+1
              kfield(1,ivar,jrocb)=iptr
              kfield(2,ivar,jrocb)=iptr
              ivar=ivar+1
              IPTR=IPTR+NPTRLL(jrocb)-1
            ENDIF
            IPTR=IPTR+1

!*       2.4      PASSIV SCALARS
            do JV=1,NFPASS
              if( iflev.ge.1 )then
                kfield(1,ivar,jrocb)=iptr
                kfield(2,ivar,jrocb)=iptr+iflev-1
                ivar=ivar+1
              endif
              IPTR=IPTR+NFLEVG
            enddo

!*       2.5      THERMODYNAMIC VARIABLES
            do JV=1,IFTHER
              if( iflev.ge.1 )then
                kfield(1,ivar,jrocb)=iptr
                kfield(2,ivar,jrocb)=iptr+iflev-1
                ivar=ivar+1
              endif
              IPTR=IPTR+NFLEVG
            enddo

          ENDIF

!*       2.6   OROGRAPHY
          IF(LDOROG)THEN
            kfield(1,ivar,jrocb)=iptr
            kfield(2,ivar,jrocb)=iptr
            ivar=ivar+1
            IPTR=IPTR+1
          ENDIF

        ENDIF


! Update number of variables to be transposed by trltog

        kvar(jrocb)=ivar-1

        if( ivar-1.gt.kflen )then
          call abor1(' sutrinv : insufficient space in kfield')
        endif

      enddo

      return
      END SUBROUTINE SUTRINV
