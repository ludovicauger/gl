      SUBROUTINE FPINTDYN(KORR2,KDYN,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,KL0,
     &                    KFPDYNB,KFPROMA,KFLDFPB,
     &                    KFPB1,KBOX)


      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNR      ,CNSP     ,
     &            CNSU3
      USE YOMFPC   , ONLY : NFPDOM
      USE YOMFP4   , ONLY : NSPAFP   ,NSPDFP   ,NGT0FPB  ,NAUX3FP  ,
     &            NGT03FP
      USE PTRFP4   , ONLY : NFLDFPD

#ifdef DOC

!**** *FPINTDYN*  - FULL-POS horizontal interpolator for dynamic fields

!                   Calculations are DM-local if distributed memory.

!     PURPOSE.
!     --------
!        Performs 12-points interpolations for each point of each field
!        within a post-processing subrow.
!        Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16

!**   INTERFACE.
!     ----------
!       *CALL* *FPINTDYN*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KORR2,KDYN,KFPDYNB,KFLDFPB are DM-global.
!        Variables KAFPB,KST,KEND,PDYN,PWSTD,PBUF,KL0,KFPROMA,KFPB1,KBOX
!         are DM-local.

!        INPUT:
!         KORR2  : second control integer for kind of
!                  correction to perform after interpolations.
!         KDYN   : number of dynamic fields in buffer.
!         KAFPB  : horizontal dimension of a field in the buffer.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         PWSTD  : weights for interpolations.
!         PBUF   : buffer which contain the fields to interpolate.
!         KL0    : index of the four western point (numbered 13, 7, 9, 15)
!                  of the 16 points interpolation grid.
!         KFPDYNB: maximum number of fields for dynamics.
!         KFPROMA: length of the output subrow.
!         KFLDFPB: number of fields in buffer.
!         KFPB1  : number of packets in buffer
!                  (necessary equal to 1 if distributed memory).
!         KBOX   : subdomain pointer.

!        OUTPUT:
!         PDYN   : output row for dynamics.

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below. 

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPINT12, FPAERO, FPHOR12.
!      Is called by FPOSHOR.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997):
!         - rewriting in a way more consistent with semi-Lagrangian code,
!           using array KL0, prior to parallelisation.
!         - parallelisation of FULL-POS.
!         - some cleaning.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      INTEGER, INTENT(IN) :: KORR2,KDYN,KAFPB,KST,KEND
      INTEGER, INTENT(IN) :: KFPDYNB,KFPROMA,KFLDFPB,KFPB1
      REAL, INTENT(IN)  :: PWSTD(KFPROMA,12), PBUF(KAFPB*KFLDFPB*KFPB1)
      INTEGER, INTENT(IN) :: KBOX(KFPROMA)
      INTEGER, INTENT(IN) :: KL0(KFPROMA,0:3)
!     OUTPUT:
      REAL, INTENT(OUT) :: PDYN(KFPROMA,KFPDYNB)
!     LOCAL:
      CHARACTER*16 CLP, CLD*12
      REAL ZNULL(KFPROMA), ZMIN(KFPROMA), ZMAX(KFPROMA)

!     ------------------------------------------------------------------

!*       1. DYNAMICS
!           --------

      ISPA2=NGT0FPB-NGT03FP
      ISPA3=NSPAFP-ISPA2
      ISPD =NSPDFP
      IAUX3=NAUX3FP
!     IAUX2 currently useless.
!     IAUX2=NAUXFPB-NAUX3FP
!     fields are stored in the following order :
!     ISPA3 ISPD ISPA2 IAUX3 IAUX2

!     * Ordinary fitted 3D:

      DO JFLD=1,ISPA3
        IADD=KAFPB*(JFLD-1)
        CLD=CNAM3DS(NFLDFPD(JFLD))
        IF (CLD.EQ.CNR) THEN
!          Relative moisture         
          ZMIN(KST:KEND)=0.
          ZMAX(KST:KEND)=1.
          CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,
     &     KL0,KFPDYNB,KFPROMA,
     &     KFLDFPB,KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &     ZMIN,ZMAX,ZDUM,ZDUM)
        ELSE
          CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,
     &     KL0,KFPDYNB,KFPROMA,
     &     KFLDFPB,KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &     ZDUM,ZDUM,ZDUM,ZDUM)
        ENDIF
      ENDDO

!     * 3D "derivatives":

      DO JFLD=ISPA3+1,ISPA3+ISPD
        IFLD=JFLD-ISPA3
        IADD=KAFPB*(JFLD-1 + (IFLD-1)*(NFPDOM-1))
        CALL FPHOR12(JFLD,IADD,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,KL0,
     &             KFPDYNB,KFPROMA,KFLDFPB,KFPB1,KBOX,NFPDOM)
      ENDDO

!     * Fitted 2D:

      DO JFLD=ISPA3+ISPD+1,ISPA3+ISPD+ISPA2
        IADD=KAFPB*(JFLD-1+ISPD*(NFPDOM-1))
        CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,
     &             KL0,KFPDYNB,KFPROMA,
     &             KFLDFPB,KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &             ZDUM,ZDUM,ZDUM,ZDUM)
        CLP=CNAM2DS(NFLDFPD(JFLD))
        IF (CLP.EQ.CNSP) THEN
!          Interpolation of log(Ps) for better consistency with PHIs
!          Recover Ps
          DO JI=KST,KEND
            PDYN(JI,JFLD)=EXP(PDYN(JI,JFLD))
          ENDDO
        ENDIF
      ENDDO

!     * Unfitted 3D:

      DO JFLD=ISPA3+ISPD+ISPA2+1,ISPA3+ISPD+ISPA2+IAUX3
        IADD=KAFPB*(JFLD-1+ISPD*(NFPDOM-1))
        CLD=CNAM3DS(NFLDFPD(JFLD))
        IF (CLD.EQ.CNR) THEN
          ZMIN(KST:KEND)=0.
          ZMAX(KST:KEND)=1.
          CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,
     &     KL0,KFPDYNB,KFPROMA,
     &     KFLDFPB,KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &     ZMIN,ZMAX,ZDUM,ZDUM)
        ELSE
          CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,
     &     KL0,KFPDYNB,KFPROMA,
     &     KFLDFPB,KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &     ZDUM,ZDUM,ZDUM,ZDUM)
        ENDIF
      ENDDO

!     * Unfitted 2D:

      DO JFLD=ISPA3+ISPD+ISPA2+IAUX3+1,KDYN
        IADD=KAFPB*(JFLD-1+ISPD*(NFPDOM-1))
        CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,
     &             KL0,KFPDYNB,KFPROMA,
     &             KFLDFPB,KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &             ZDUM,ZDUM,ZDUM,ZDUM)
        CLP=CNAM2DS(NFLDFPD(JFLD))
        IF (CLP.EQ.CNSP) THEN
!          Interpolation of log(Ps) for better consistency with PHIs
!          Recover Ps
          DO JI=KST,KEND
            PDYN(JI,JFLD)=EXP(PDYN(JI,JFLD))
          ENDDO
        ELSEIF(CLP.EQ.CNSU3) THEN
!          Jet pressure : jet may be missing
          CALL FPAERO(JFLD,IADD,KAFPB,KST,KEND,PDYN,PWSTD,PBUF,KL0,
     &     KFPDYNB,KFPROMA,KFLDFPB,KFPB1)
        ENDIF
      ENDDO

!     * Set to zero for memaining fields by security.

      DO JFLD=KDYN+1,KFPDYNB
        DO JI=KST,KEND
          PDYN(JI,JFLD)=0.                            ! useful ?
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPINTDYN
