      SUBROUTINE FPADD3P(KFLDFPB,PB1,PB1A)


      USE YOMGEM   , ONLY : NGPTOT
      USE YOMDIM   , ONLY : NPROMA
      USE YOMMP    , ONLY : NFPCORE  ,NAFPB1

#ifdef DOC

!**** *FPADD3P*

!      Copy and reorganize PB1 from NPROMA blocked form to NAFPB1 form.
!      Add space for 3 extra points for each full latitude.
!      New structure is stored in PB1A.

!      This routine is called only if distributed memory (DM-local
!      computations).

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *FPADD3P(...)*

!        Explicit arguments :
!        --------------------
!         INPUT:
!         - KFLDFPB   : number of fields.
!         - PB1       : input buffer.

!         OUTPUT:
!         - PB1A      : output buffer.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      none.
!      Is called by SCAN2MSM/DM, CPCLIMO.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!        K. YESSAD (MARCH 1997), after routine SLADD3P. 

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) :: KFLDFPB
      REAL,INTENT(IN) :: PB1(NPROMA,KFLDFPB,(NGPTOT-1)/NPROMA+1)
!     OUTPUT:
      REAL,INTENT(OUT) :: PB1A(NAFPB1,KFLDFPB,1)

      ZHUGE=HUGE(ZZZ)

      DO JFLD=1,KFLDFPB
        DO JROF=1,NAFPB1
          PB1A(JROF,JFLD,1)=ZHUGE
        ENDDO
      ENDDO

      DO JNUM=1,NGPTOT,NPROMA
        IBLOCK=(JNUM-1)/NPROMA+1
        DO JFLD=1,KFLDFPB
          DO JROF=JNUM,MIN(JNUM-1+NPROMA,NGPTOT)
            PB1A(NFPCORE(JROF),JFLD,1)=PB1(JROF-JNUM+1,JFLD,IBLOCK)
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPADD3P
