      SUBROUTINE MAXGPFV(KFLDPTP,PMAX)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,LIOGPP   ,
     &            LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGSAL   ,NDGENG   ,
     &            NDLON    ,NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,
     &            NPROMA
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMDPHY  , ONLY : NGP
      USE YOMPHYDS , ONLY : NFLDPTP  ,NFLDGB   ,NMAXGCOD
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETA   ,MYSETB
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMSC2   , ONLY : NLATPBF

#ifdef DOC

!**** *MAXGPFV*  - COMPUTE MAXIMUM VALUE OF A GRIDPOINT FIELD

!     PURPOSE.
!     --------
!        EXTRACT A FIELD FROM MODEL WORKFILE OR ARRAY, THEN COMPUTE
!        MAXIMUM VALUE. IF THE FIELD IS NOT FOUND, NOTHING IS DONE.

!**   INTERFACE.
!     ----------
!       *CALL* *MAXGPFV*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KFLDPTP and PMAX are DM-global.

!        INPUT:
!         KFLDPTP : POINTER OF THE FIELD TO BE EXTRACTED

!        OUTPUT:
!         PMAX    : MAXIMUM VALUE OF EXTRACTED FIELD

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        EXTGPF if not DM, SC2RDG if DM.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        Modified : 95-12-18 R. El Khatib (case LRPOLE)
!        Modified by K. YESSAD (APRIL 1997): parallelisation of FULL-POS.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - ZREAL does not contain polar values any longer, and non polar
!            values are stored from its element 1, so (IGL1,IGL2) is always
!            (1,NDGLG).
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KFLDPTP
      REAL,INTENT(OUT) :: PMAX
!     LOCAL: 
!     * Remark: the actual useful dimension for ZREAL and ZREALG is NGPTOTG.
!       Dimension NDLON*(NDGLG+2) is kept for consistency with ORCVGPF and 
!       EXTGPF.
      REAL ZREAL(NDLON*(NDGLG+2))
      REAL ZREALG(NDLON*(NDGLG+2))
      REAL,ALLOCATABLE :: ZREALL(:)
      REAL,ALLOCATABLE :: ZGPP(:,:) 

      INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
      END INTERFACE            
!     ------------------------------------------------------------------

!*    1.  EXTRACT FIELD AND COMPUTE MAXIMUM VALUE
!         ---------------------------------------

      ISTAF=0
      DO JF=1,NMAXGCOD
        IF (NFLDPTP(JF).EQ.KFLDPTP) THEN
          ISTAF=JF
          IPARAM=NFLDGB(ISTAF)
          IFLDPTR=NFLDPTP(ISTAF)
          EXIT
        ENDIF 
      ENDDO

!     * Define "main" processor IPROC1.

      IPROCA1=1
      IPROCB1=1
      CALL SET2PE(IPROC1,IPROCA1,IPROCB1,0,0)
      LLPROC1=(MYSETA.EQ.IPROCA1).AND.(MYSETB.EQ.IPROCB1)

      IF (ISTAF.EQ.0) THEN
        WRITE (NULOUT,*) ' MAXGPFV : POINTER ',KFLDPTP, ' IS UNKNOWN'
      ELSE

        IF (LMESSP) THEN

          ALLOCATE(ZREALL(NGPTOTMX))

!          * Fetch DM-local data ZREALL in GPPBUF.

          ALLOCATE(ZGPP(NPROMA,NGP))
          DO JKGLO=1,NGPTOT,NPROMA

            IST=1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
            IPCT=NLATPBF(1)

            IF (LIOGPP) CALL ABOR1
     &       (' MAXGPFV : IO SCHEME NOT AVAILABLE WITH DM ')

            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,
     &       GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JKGLO,
     &       LIOGPP,IST,IEND,NPCKFGP,NEXPBGP,ZGPP)

            DO JROF=IST,IEND
              ZREALL(JROF+JKGLO-1)=ZGPP(JROF,IFLDPTR)
            ENDDO

          ENDDO

          DEALLOCATE(ZGPP)

!          * Communicate DM-local data ZREALL to the DM-global array 
!            ZREAL in the "main" processor IPROC1.


          CALL OSNDGPF(ZREALL,IPARAM,0,IPROC1)

          IF (LLPROC1) THEN
            IF (NPROC.EQ.1) THEN
!             NGPTOT=NGPTOTG in this case.
              ZREAL(1:NGPTOTG)=ZREALL(1:NGPTOTG)
            ELSE
              CALL ORCVGPF(ZREALG,ZREALL(1),IPARAM,0)
              ZREAL(1:NGPTOTG)=ZREALG(1:NGPTOTG)
            ENDIF
          ENDIF

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' MAXGPFV: ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF

          DEALLOCATE(ZREALL)

!         First and last rows in ZREAL : 
          IGL1=1
          IGL2=NDGLG

        ELSE

!          * Fetch data ZREAL in GPPBUF. Polar values are computed in EXTGPF.

          CALL EXTGPF(1,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF,
     &     NLENGPPB,NSTAGPPB,NFLDPTP,ISTAF,NPCKFGP,
     &     NEXPBGP,ZREAL)

!         First and last rows in ZREAL : 
          IGL1=1
          IGL2=NDGLG

        ENDIF

        IF ((LMESSP.AND.LLPROC1).OR.(.NOT.LMESSP)) THEN

!          * Computes the maximum PMAX of field ZREAL in the "main" processor
!            IPROC1 and prints it.

          ILEN=0
          PMAX=ZREAL(ILEN+MAX(NDLUN,1))

          DO JGL=MAX(NDGUN,IGL1),MIN(NDGUX,IGL2)
            DO JLON=MAX(NDLUN,1),MIN(NDLUX,NLOENG(JGL))
              PMAX=MAX(PMAX,ZREAL(ILEN+JLON))
            ENDDO
            ILEN=ILEN+NLOENG(JGL)
          ENDDO

          WRITE (NULOUT,*) ' MAXGPFV : POINTER = ',KFLDPTP,
     &     ' MAX. VALUE = ', PMAX

        ENDIF

!        * Communicates PMAX to all other processors if DM.

        IF (LMESSP) THEN

! send PMAX 
          IF( LLPROC1 )THEN
            DO JB=1,NPRGPEW
              DO JA=1,NPRGPNS
                CALL SET2PE(ISND,JA,JB,0,0)
                ITAG=MTAGDISTGP+NPROC+ISND
                CALL MPE_SEND(PMAX,1,MREALT,NPRCIDS(ISND),
     &           ITAG,0,0,0,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' MAXGPFV:ERROR IN MPE_SEND')
                ENDIF
              ENDDO
            ENDDO
          ENDIF

! receive PMAX

          ILEN=1
          IRCV=1
          ITAG=MTAGDISTGP+NPROC+MYPROC
          CALL MPE_RECV(PMAX,ILEN,MREALT,NPRCIDS(IRCV),
     &     ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
          IF (IERR.LT.0 .OR. ILRECV.NE.ILEN ) THEN
            CALL ABOR1(' MAXGPFV:ERROR IN MPE_RECV')
          ENDIF

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' MAXGPFV: ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
           
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MAXGPFV
