      SUBROUTINE FPCORDYN(KFIELDS,KGPST,KGPEND,PROW,KFLDROW,KFPROMA,
     &                    LD3D,CD3,CD2)


      USE YOMAFN   , ONLY : CNR      ,CNSP     ,CNSU3

#ifdef DOC

!**** *FPCORDYN*  - FULL-POS corrector for dynamic fields after 
!                   horizontal interpolations

!     PURPOSE.
!     --------
!        To correct dynamic fields after the horizontal interpolations that 
!        may create overshoots, or to recover the requested fields.

!**   INTERFACE.
!     ----------
!       *CALL* *FPCORDYN*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS  : number of fields to treat
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         KFLDROW  : number of fields in row.
!         KFPROMA  : length of the output row.
!         LD3D     : .TRUE. if the field is 3D ; else 2D
!         CD3      : name of 3D field
!         CD2      : name of 2D field
!        INPUT/OUTPUT:
!         PROW     : fields rows to correct.

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below. 

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPHOR12.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-02 from FPINTDYN
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN)   :: KFIELDS, KGPST, KGPEND
      INTEGER, INTENT(IN)   :: KFLDROW, KFPROMA
      LOGICAL, INTENT(IN)   :: LD3D(KFIELDS)
      CHARACTER, INTENT(IN) :: CD2*16(KFIELDS), CD3*12(KFIELDS)

      REAL,    INTENT(INOUT) :: PROW(KFPROMA,KFLDROW)

      REAL ZDUM(KFPROMA), ZMIN(KFPROMA), ZMAX(KFPROMA)

!     ------------------------------------------------------------------

      DO JFLD=1,KFIELDS

        IF (LD3D(JFLD)) THEN
          IF (CD3(JFLD).EQ.CNR) THEN
!           0. < Relative moisture < 1.
            ZMIN(KGPST:KGPEND)=0.
            ZMAX(KGPST:KGPEND)=1.
            ICOR=6
          ELSE
            ICOR=0
          ENDIF
        ELSE
          IF (CD2(JFLD).EQ.CNSP) THEN
!           Interpolation of log(Ps) for better consistency with PHIs
!           => Recover Ps
            DO JI=KGPST,KGPEND
              PROW(JI,JFLD)=EXP(PROW(JI,JFLD))
            ENDDO
            ICOR=0
          ELSEIF(CD2(JFLD).EQ.CNSU3) THEN
!           Jet pressure > 0.
            ZMIN(KGPST:KGPEND)=0.
            ICOR=4
          ELSE
            ICOR=0
          ENDIF
        ENDIF

        IF (ICOR.NE.0) THEN
          CALL FPHOR12(JFLD,KGPST,KGPEND,PROW,KFLDROW,KFPROMA,ICOR,ZDUM,
     &     ZDUM,ZMIN,ZMAX,ZDUM,ZDUM)
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPCORDYN
