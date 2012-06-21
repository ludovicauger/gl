      SUBROUTINE ELSRWBUF

!**** *ELSWF* - write GT3BUF
!     -------   

!** Interface :
!   ----------
!              *CALL* *ELSRWBUF
!   Explicit arguments :
!   -------------------
!            NONE
!   Method.
!   ------

!    Once upon a time ... there were two pretty routines: elswf & erw
!    and they have loved each other so much ...
!                  <==>  coupling

!   Reference.
!   ---------
!        Documentation of ARPEGE/ALADIN
!   Author.
!   ------
!        V. Ivanovici

!   Modifications.
!   -------------
!        Original : 96-05-22
!        Modified : V.I. & L.D.  clean coupling
!        Modified : L.D. 96-06-03 -> AL06
!----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YEMDIM   , ONLY : NG3D3    ,NG2D3
      USE YEMGT3B  , ONLY : NEDLST
      USE YOMCT0   , ONLY : LMESSP
      USE YEMCT0   , ONLY : LEIOLS
      USE YOMGEM   , ONLY : NGPTOT
      USE YEMCT3   , ONLY : LESWLS

      IMPLICIT LOGICAL (L)


!---------------------------------------------------------------------------

!*   2. Filling of array ZCAF3 with E+I area of ZGT0 type variables
!       ------------------------------------------------------------

      IFIELD = NG3D3*NFLEVG + NG2D3

      IF (LESWLS) THEN
        IBEG=0
      ELSE
        IBEG=NEDLST*IFIELD
      ENDIF

      IF (LMESSP) THEN
        IBLOCKS=(NGPTOT-1)/NPROMA+1
      ELSE
        IBLOCKS=1
      ENDIF

      CALL ELSWA3 ( IBEG, IBLOCKS)



!*   3. Copy in the I/O work file :
!       --------------------------


      IF(LEIOLS) THEN
        CALL ABOR1('ABORT')
      ENDIF

      RETURN
      END SUBROUTINE ELSRWBUF
