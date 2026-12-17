! Static, single-host DCI for the real, single-grid primal solver.
! Tables are sorted by peer and original DCI row, independent of partition.
module externalDCI
    use constants
    implicit none
    logical, save :: dciActive = .false.
    ! load, native assembly, donor search, flood, exchange, test, explicit cut
    integer(kind=intType), save :: dciCounts(7) = 0, dciVars(24) = 0
    integer(kind=intType), allocatable, save :: srcCell(:,:), dstCell(:,:)
    integer(kind=intType), allocatable, save :: ns(:), nr(:), ds(:), dr(:)
    real(kind=realType), allocatable, save :: tx(:), rx(:)
contains
    subroutine installDCI(src, dst, sends, recvs)
        use communication, only: nProc
        integer(kind=intType), intent(in) :: src(:,:), dst(:,:), sends(:), recvs(:)
        integer :: p
        srcCell = src
        dstCell = dst
        ns = sends
        nr = recvs
        allocate(ds(nProc),dr(nProc))
        ds(1)=0
        dr(1)=0
        do p=2,nProc
            ds(p)=ds(p-1)+ns(p-1)
            dr(p)=dr(p-1)+nr(p-1)
        end do
        allocate(tx(24*max(1,sum(ns))),rx(24*max(1,size(dst,2))))
        dciActive=.true.
        dciCounts(1)=dciCounts(1)+1
    end subroutine installDCI

    subroutine exchangeDCI(nvar)
        use block, only: flowDoms
        use communication, only: adflow_comm_world
        use utils, only: EChk, terminate
        integer(kind=intType), intent(in) :: nvar
        integer(kind=intType) :: m, c, b, i, j, k, p
        integer :: ierr
        if (nvar<1.or.nvar>size(dciVars)) call terminate("exchangeDCI","Invalid number of channels")
        dciCounts(5)=dciCounts(5)+1
        dciVars(nvar)=dciVars(nvar)+1
        ! realCommVars uses lower bound one for the block's zero-based halo array.
        do m=1,sum(ns)
            b=srcCell(1,m)
            i=srcCell(2,m)+1
            j=srcCell(3,m)+1
            k=srcCell(4,m)+1
            do c=1,nvar
                tx(nvar*(m-1)+c)=flowDoms(b,1,1)%realCommVars(c)%var(i,j,k)
            end do
        end do
        ! Self entries are last and are copied locally (no MPI self message).
        do m=1,size(dstCell,2)-sum(nr)
            p=sum(ns)+m
            b=srcCell(1,p)
            i=srcCell(2,p)+1
            j=srcCell(3,p)+1
            k=srcCell(4,p)+1
            do c=1,nvar
                rx(nvar*(sum(nr)+m-1)+c)=flowDoms(b,1,1)%realCommVars(c)%var(i,j,k)
            end do
        end do
        call MPI_Alltoallv(tx,nvar*ns,nvar*ds,adflow_real,rx,nvar*nr,nvar*dr,adflow_real,adflow_comm_world,ierr)
        call EChk(ierr,__FILE__,__LINE__)
        do m=1,size(dstCell,2)
            b=dstCell(1,m)
            i=dstCell(2,m)+1
            j=dstCell(3,m)+1
            k=dstCell(4,m)+1
            do c=1,nvar
                flowDoms(b,1,1)%realCommVars(c)%var(i,j,k)=rx(nvar*(m-1)+c)
            end do
        end do
    end subroutine exchangeDCI
end module externalDCI
