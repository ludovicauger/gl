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
      IMPLICIT NONE
      INTEGER :: GET_OPT
      character(len=*) clopt,clarg
      character(len=len(clarg)) copt
      character*1 copt1
      logical llmpoff
      INTEGER :: iarg, nbargs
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
      end
#ifdef SV2
      subroutine getarg(iarg, clarg)
      integer, intent(in) :: iarg
      character(len=*), intent(out) :: clarg
      integer ilen, ierr
      call PXFGETARG(iarg,clarg,ilen,ierr)
      end
      integer function iargc()
      iargc = IPXFARGC()
      end
#endif
