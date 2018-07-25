      MODULE mod_clsver

      use glkind, only : jpim

      implicit none

      integer(kind=jpim), allocatable :: fclsob(:,:,:), fclsmd(:,:,:), nclsob(:), nclsmd(:)

      integer(kind=jpim), allocatable :: fcls(:,:)
      logical, allocatable :: linemask(:,:)

      END MODULE mod_clsver
