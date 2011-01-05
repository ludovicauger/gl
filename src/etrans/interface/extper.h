SUBROUTINE EXTPER(PWORK,KDIM,KPSTA,KPOINTS,KFLDS,KUNITS,&
  & KPOINTERS,KALFA) 

!   purpose  :
!   --------
!     Make spline extension.

!    *CALL* *EXTPER(PWORK,KDIM,KPSTA,KPOINTS,KFLDS,KUNITS,&
!         & KPOINTERS,KALFA)

!      externals :
!      ----------
!             None

!      explicit arguments :
!      ------------------
!     PWORK   : Input:  values in C U I area
!             : Output: input+(spline extension on the E area)
!     KDIM    : Dimension of the C U I U E unit of work (one row or one m)
!     KPSTA   : Position where the unit of work starts
!     KPOINTS : Position where the unit of work ends       
!     KFLDS   : number of 2D fields
!     KUNITS  : Number of units of work
!     KPOINTERS : Array of pointers for the units of work
!     KALFA : boundary condition of a spline:
!             = 0 ... natural spline
!             = 1 ... boundary condition computed differentially
!                      (additional option)
!      references :
!      ----------

!      author :
!      ------
!         M. Hortal 03-11-2009
!      -----------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN , ONLY : NULOUT

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWORK(:,:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPOINTS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KUNITS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPOINTERS(:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KALFA 

END SUBROUTINE EXTPER
