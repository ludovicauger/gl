      SUBROUTINE MUPDTS (LDSCALE,LDMEMO,KDPROB,KMUPD,KMTRA)

!***  *MUPDTS* initialize the hessian management.

!**   PURPOSE.
!     --------
!     This routine has to return:
!       kmupd:  the numer of updates to form the approximate hessien h,
!       ldmemo = .true.  if the vectors y and s used to form h are
!                        stored in core memory,
!                .false. otherwise,
!     when ldmemo=.false., the routine `ystbl', which stores and
!     restores (y,s) pairs, has to be rewritten.

!**   INTERFACE.
!     ----------

!       *CALL MUPDTS(...)*  called from M1QN3

!     EXPLICIT ARGUMENTS :
!     --------------------
!     In: LDSCALE =.T. if warm restart.
!     Out: LDMEMO in-core/disk switch.
!     In: KDPROB dimension of the problem
!     Out: KMUPD  number of updates of the hessian
!     In: KMTRA  dimension of the working array.

!     IMPLICIT ARGUMENTS :
!     --------------------
!        LINMEM : global in-core/disk switch in common YOMIOMI

!     METHOD.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal
!     AUTHOR.
!     -------
!        Jean-Noel Thepaut  and Mats Hamrud *ECMWF*

!     MODIFICATIONS.
!     --------------
!        Original : 92-02-26
!        95-12-22 F. Bouttier : remove Hessian MIO reading (done before M1QN3)
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMIOMI  , ONLY : NMUPD    ,LINMEM

      IMPLICIT LOGICAL(L)
      LOGICAL, INTENT(IN)  :: LDSCALE
      LOGICAL, INTENT(OUT) :: LDMEMO
      INTEGER, INTENT(IN)  :: KDPROB,KMTRA
      INTEGER, INTENT(OUT) :: KMUPD

!*    1.  DEFINE NUMBER OF UPDATES AND INITIALIZE LDMEMO.
!     ---------------------------------------------------

      LDMEMO=LINMEM
      IF(LDMEMO) THEN
        IF(LDSCALE) THEN
          KMUPD=(KMTRA-3*KDPROB)/(2*KDPROB+1)
        ELSE
          KMUPD=(KMTRA-4*KDPROB)/(2*KDPROB+1)
        ENDIF
        IF(KMUPD.NE.NMUPD)
     &    WRITE(NULOUT,*) 'MUPDTS WARNING: Update number inconsistency'
      ELSE
        KMUPD=NMUPD
      ENDIF

      RETURN
      END SUBROUTINE MUPDTS
