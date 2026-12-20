program unit_tests
  use precision
  use quadrature
  use domain
  use fem
  use solver
  use errors
  implicit none
  type(mesh_t):: m
  type(csr_t):: a
  real(dp):: lam(3,7),w(7),q,ref,area,g(2,3),l2,hs,h1,linf,rr
  real(dp),allocatable:: b(:),u(:),v(:),av(:),exact_u(:)
  integer:: i,j,k,it,idx,e
  call rule(lam,w)
  call check(abs(sum(w)-1.0_dp)<1e-13_dp,'somme poids')
  call check(all(w>0),'poids positifs')
  do i=0,5
    do j=0,5-i
      ! Triangle reference (0,0),(1,0),(0,1).
      q=0.5_dp*sum(w*lam(2,:)**i*lam(3,:)**j)
      ref=fact(i)*fact(j)/fact(i+j+2)
      call check(abs(q-ref)<1e-13_dp,'exactitude monomes degre <=5')
    end do
  end do
  call build_mesh(8,m)
  call check(m%nv==81.and.m%nt==128,'comptage maillage')
  call check(count(m%boundary)==32,'comptage bord')
  q=0
  do e=1,m%nt
    call geometry(m%xy(:,m%tri(:,e)),area,g)
    q=q+area
    call check(maxval(abs(sum(g,dim=2)))<1e-13_dp,'partition unite gradients')
    call check(maxval(abs(matmul(m%xy(:,m%tri(:,e)),transpose(g)) &
      -reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2])))<1e-13_dp,'reproduction affine')
  end do
  call check(abs(q-1.0_dp)<1e-13_dp,'aire totale')
  call assemble(m,2,a,b)
  allocate(u(m%nv),v(m%nv),av(m%nv),exact_u(m%nv))
  ! Verifier explicitement la symetrie, y compris les lignes de bord.
  do i=1,a%n
    do k=a%row(i),a%row(i+1)-1
      j=a%col(k); ref=0
      do idx=a%row(j),a%row(j+1)-1
        if(a%col(idx)==i) ref=a%val(idx)
      end do
      call check(abs(a%val(k)-ref)<1e-13_dp,'symetrie CSR')
    end do
  end do
  do i=1,m%nv
    exact_u(i)=sin(real(i,dp))
  end do
  call matvec(a,exact_u,v)
  call pcg(a,v,u,1e-12_dp,1000,it,rr)
  call check(maxval(abs(u-exact_u))<1e-9_dp,'PCG solution algebrique connue')
  call matvec(a,u,av)
  call check(sqrt(sum((v-av)**2))/sqrt(sum(v*v))<1e-12_dp,'vrai residu')
  call check(dot_product(exact_u,v)>0.0_dp,'energie positive vecteur test')
  v=0
  call pcg(a,v,u,1e-12_dp,1000,it,rr)
  call check(maxval(abs(u))==0.0_dp.and.it==0,'second membre nul')
  ! Test independant du calcul des normes : uh=0, solution polynomiale exacte.
  ! ||u||L2=1/30, |u|H1^2=1/45, ||u||H1^2=7/300.
  u=0
  call compute_errors(m,u,2,l2,hs,h1,linf)
  call check(abs(l2-1.0_dp/30)<1e-8_dp,'norme L2 reference polynomiale')
  call check(abs(hs-sqrt(1.0_dp/45))<1e-12_dp,'semi norme H1 reference')
  call check(abs(h1*h1-l2*l2-hs*hs)<1e-14_dp,'identite H1')
  call check(abs(linf-1.0_dp/16)<1e-13_dp,'maximum echantillonne polynomial')
  print *, 'Tous les tests unitaires ont reussi.'
contains
  subroutine check(ok,msg)
    logical,intent(in):: ok
    character(*),intent(in):: msg
    if(.not.ok) then
      print *, 'ECHEC: ',msg
      error stop 1
    end if
  end subroutine
  real(dp) function fact(n) result(f)
    integer,intent(in):: n
    integer:: k
    f=1
    do k=2,n
      f=f*k
    end do
  end function
end program
