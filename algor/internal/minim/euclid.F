      subroutine euclid (n,x,y,ps)
      use control_vectors
      integer n
      real ps
      type (control_vector) :: x,y
c
      ps = dot_product(x,y)
      return
      end
