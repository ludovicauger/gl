      function get_opt(clopt,clarg,llmpoff)
      use mpl_arg_mod
!
!     CRAY function
!
!     The get_opt utility breaks up options in command lines for easy parsing
!     by shell procedures and checks for legal options.
!     CLOPT is a string of recognized option letters.
!     CLARG is the option-argument.
!
!     Author : Vijay Saravane *METEO-FRANCE*
!
      USE PARKIND1, ONLY : JPIM
!Disable because iargc() issue       IMPLICIT NONE
      INTEGER(KIND=JPIM) :: GET_OPT
      CHARACTER(LEN=*) :: clopt,clarg
      CHARACTER(LEN=len(clarg)) :: copt
      CHARACTER(LEN=1) :: copt1
      LOGICAL :: llmpoff
      INTEGER(KIND=JPIM) :: iarg, nbargs
      data iarg /1/
      save iarg
!
!-----------------------------------------------
!
#ifdef T3D
      nbargs=IPXFARGC()
#else
      if (llmpoff) then
        nbargs=iargc()
      else
        nbargs=mpl_iargc()
      endif
#endif
! si on a lu tous les arguments on sort ...
      if (iarg.gt.nbargs) then
         get_opt = 0
         return
      endif
! sinon on prend l'option en cours ...
#ifdef T3D
      call PXFGETARG(iarg,copt,ilen,ierr)
#else
      if (llmpoff) then
        call getarg(iarg,copt)
      else
        call mpl_getarg(iarg,copt)
      endif
#endif
      copt1=copt(2:2)
! si c'est pas une bonne option on sort ...
      if (index(clopt,copt1).eq.0) then
         get_opt = 0
         return
      endif
! sinon on prend l'argument de l'option
! cet argument est utilise dans getvarg
      if (len_trim(copt).ge.3) then  ! l argument est colle a l'option
         clarg=copt(3:len_trim(copt))
         iarg=iarg+1
      else                           ! l argument est separe par un blanc
#ifdef T3D
         call PXFGETARG(iarg+1,clarg,ilen,ierr)
#else
         if (llmpoff) then
           call getarg(iarg+1,clarg)
         else
           call mpl_getarg(iarg+1,clarg)
         endif
#endif
         iarg=iarg+2
      endif
!
! et on retourne la valeur du caractere de l'option
      get_opt = iachar(copt1)
!
      return
      endfunction get_opt
!
!
#ifdef SV2
      subroutine getarg(iarg, clarg)
      USE PARKIND1, ONLY : JPIM
      IMPLICIT NONE
      INTEGER(KIND=JPIM), intent(in) :: iarg
      CHARACTER(LEN=*), intent(out) :: clarg
      INTEGER(KIND=JPIM) :: ilen, ierr
      call PXFGETARG(iarg,clarg,ilen,ierr)
      endsubroutine getarg
!
!
      function iargc()
      USE PARKIND1, ONLY : JPIM
      IMPLICIT NONE
      INTEGER(KIND=JPIM) :: iargc
      iargc = IPXFARGC()
      endfunction iargc
#endif
