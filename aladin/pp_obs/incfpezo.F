      SUBROUTINE INCFPEZO(PFIELDE,PFIELDEG,KFLDSL,
     &   KNUMFL)
      USE YOMCT0 ,  ONLY : NPROC, LMESSP
      USE YOMFPD ,  ONLY : NLON, NLAT, NFPLUX, NFPGUX
      USE YOMFPEZO, ONLY : NFPEL, NFPEG, NFPROMEL, NSTREFP, NFPEX
#ifdef DOC
!**** *INCFPEZO* -  copy ezone arrays from 
!       c+i+e arrays  (used only by DM version)

!        EXPLICIT ARGUMENTS
!        ------------------
! PFIELDEG: local according to gridpoints, global according to fields 
! PFIELDE:  opposite of PFIELDEG 
! KFLDSL: Number of local fields
! KNUMFL: real number of fields in buffer/workfile
!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     Calls DISGRIDFP
!     Is called by FPEZONE
!     AUTHOR.
!     -------
!        G. Radnoti

!     MODIFICATIONS.
!     --------------
!        980909 ORIGINAL
!     ------------------------------------------------------------------

#endif

    
      IMPLICIT LOGICAL(L)
      REAL PFIELDE(NFPEG,KFLDSL)
      REAL PFIELDEG(NFPEL,KNUMFL)
            
      INTEGER IFPRGPNUM(NPROC) 
      INTEGER,ALLOCATABLE :: IFPRGPIND(:,:)      
! Go from field-by-field distribution to point-by-point distribution
               IFPEL=NFPEG/NSTREFP
               IMOD=MOD(NFPEG,NSTREFP)
               ISUM=0
               IFPRGPNUM(:)=0
               ALLOCATE(IFPRGPIND(NFPEX,NPROC))
               IFPRGPIND(:,:)=-999
               DO JPROC=1,NSTREFP
                IFPRGPNUM(JPROC)=IFPEL+MIN(1,IMOD/JPROC)
                DO J=1,IFPRGPNUM(JPROC)
                 IFPRGPIND(J,JPROC)=ISUM+J
                ENDDO
                ISUM=ISUM+IFPEL+MIN(1,IMOD/JPROC)
               ENDDO
               CALL DISGRIDFP(PFIELDE,PFIELDEG,KNUMFL,
     &         NFPEG,NFPEL,NFPEX,IFPRGPIND,IFPRGPNUM,KFLDSL,NSTREFP)
               DEALLOCATE(IFPRGPIND)
      RETURN
      END                            
      
