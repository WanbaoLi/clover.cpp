/*!
        @file    channel.cpp

        @brief   通道与通道集合的实现

        @author  Hideo Matsufuru  (matsufuru)
 */

#include "runtime/channel.h"
#include "runtime/layout.h"

/*
       使用 std::vector 并将分配器模板化的版本
       本类是与模板无关的部分
                               [5 May 2022 I.Kanamori]
 */

// 类 Channel_communicator

/**
   send_init() 方法创建一个通道实例，封装持久通信对象，
   沿 idir 方向向位于上方或下方（由 ipm 指定）的相邻进程发送数据。
   count 表示以元素个数（字节）计的缓冲区大小。
 */
int Channel_communicator::send_init(int count, int idir, int ipm, void *buf) {
    LOG;

    assert(ipm == 1 || ipm == -1);
    assert(Communicator_impl::Layout::m_ndim <= max_dimension);

    //  m_buf.resize(count);

    int dest = (ipm == Forward) ? Communicator_impl::Layout::m_ipe_up[idir]
                                : Communicator_impl::Layout::m_ipe_dn[idir];
    int tag = idir + max_dimension * (((ipm == Forward) ? 0 : 1) + 2 * Communicator::nodeid());

    int retv = MPI_Send_init(buf, sizeof(element_type) * count, MPI_BYTE, dest, tag,
                             Communicator_impl::world(), &m_request);

    return retv;
}

/**
   recv_init() 方法创建一个通道实例，封装持久通信对象，
   沿 idir 方向从位于上方或下方（由 ipm 指定）的相邻进程接收数据。
   count 表示以元素个数（字节）计的缓冲区大小。
 */
int Channel_communicator::recv_init(int count, int idir, int ipm, void *buf) {
    LOG;

    assert(ipm == 1 || ipm == -1);
    assert(Communicator_impl::Layout::m_ndim <= max_dimension);

    //  m_buf.resize(count);

    int src = (ipm == Forward) ? Communicator_impl::Layout::m_ipe_up[idir]
                               : Communicator_impl::Layout::m_ipe_dn[idir];
    int tag = idir + max_dimension * (((ipm == Forward) ? 1 : 0) + 2 * src);

    int retv = MPI_Recv_init(buf, sizeof(element_type) * count, MPI_BYTE, src, tag,
                             Communicator_impl::world(), &m_request);

    return retv;
}

Channel_communicator::Channel_communicator() { LOG; }

Channel_communicator::~Channel_communicator() { LOG; }

int Channel_communicator::start() {
    LOG;
    return MPI_Start(&m_request);
}

int Channel_communicator::wait() {
    LOG;
    return MPI_Wait(&m_request, &m_status);
}

// 类 ChannelSet
ChannelSet::ChannelSet(int count) : m_array(count), m_status(count), m_nreq(0) { LOG; }

int ChannelSet::append(const MPI_Request &r) {
    LOG;

    if (m_nreq >= m_array.size()) {
        return MPI_ERR_BUFFER;
    }
    m_array[m_nreq++] = r;

    return MPI_SUCCESS;
}

int ChannelSet::start() {
    LOG;
    return MPI_Startall(m_nreq, &m_array[0]);
}

int ChannelSet::wait() {
    LOG;
    //  return MPI_Waitall(m_nreq, &m_array[0], (MPI_Status *)0);
    return MPI_Waitall(m_nreq, &m_array[0], &m_status[0]);
}

// 使用默认分配器的 Channel
template class Channel_impl<std::allocator<char>>;
