/*!
        @file    channel.h

        @brief   异步通信用通道类

        @author  Hideo Matsufuru  (matsufuru)
 */

/*
   使用 std::vector 并将分配器模板化的版本
                            [5 May 2022 I.Kanamori]
 */
#ifndef CHANNEL_H_INCLUDED
#define CHANNEL_H_INCLUDED

#include <mpi.h>
#include <cassert>
#include <vector>

#include "runtime/communicator.h"
#include "aligned_allocator_impl.h"

// 前置声明
class ChannelSet;

//! 用于异步通信的通道类

/**
   Channel_impl 类定义发送方与接收方之间用于异步数据传输的通信通道。
   它实际只提供半条通道：发送端或接收端。
   本类封装 MPI 持久通信以及发送/接收缓冲区。
   与模板无关的通信子部分定义在 Channel_communicator 类中。

   缓冲区通过 operator[] 访问，用法与普通容器或数组相同。

   start() 方法启动异步数据传输，wait() 方法等待操作完成。
   通道实例创建后，会针对同一通信通道反复复用。
 */

class Channel_communicator {
  public:
    typedef char element_type;
    static constexpr int max_dimension = 8;

    Channel_communicator(); //!< 构造函数。
    //  Channel_communicator(const int count); //!< constructor with buffer size (count bytes)
    virtual ~Channel_communicator(); //!< 析构函数

    int start(); //!< 启动异步通信
    int wait();  //!< 等待完成

    int send_init(int count, int idir, int ipm, void *buf);
    int recv_init(int count, int idir, int ipm, void *buf);

    //! MPI_Request 的访问器
    MPI_Request &get_request() { return m_request; }

  private:
    MPI_Request m_request; //!< MPI 持久通信的句柄
    MPI_Status m_status;   //!< MPI 状态信息的句柄

    friend class Communicator_impl;
    //  friend class ChannelSet;
};

template <typename ALLOCATOR> class Channel_impl {
  public:
    typedef typename Channel_communicator::element_type element_type;
    typedef ALLOCATOR allocator_t;
    typedef std::vector<element_type, allocator_t> container_type;

    Channel_impl() : m_buf(0), m_ptr(nullptr) {} //!< 构造函数。
    Channel_impl(const int count)
        : m_buf(count), m_ptr(&m_buf[0]) {} //!< 指定缓冲区大小（count 字节）的构造函数
    // 使用默认析构函数
    // ~Channel_impl();       //!< destructor

    //! 缓冲区访问器
    inline element_type &operator[](unsigned int idx) { return m_buf[idx]; }
    //! 缓冲区访问器
    inline element_type operator[](unsigned int idx) const { return m_buf[idx]; }
    //! 缓冲区访问器；返回指向首元素的指针。
    inline element_type *ptr() const { return m_ptr; }

    // 通信
    int start() { return m_comm.start(); } //!< 启动异步通信
    int wait() { return m_comm.wait(); }   //!< 等待完成

    int send_init(int count, int idir, int ipm) {
        m_buf.resize(count);
        m_ptr = &m_buf[0];
        return m_comm.send_init(count, idir, ipm, (void *)m_ptr);
    }

    int recv_init(int count, int idir, int ipm) {
        m_buf.resize(count);
        m_ptr = &m_buf[0];
        return m_comm.recv_init(count, idir, ipm, (void *)m_ptr);
    }

    MPI_Request &get_request() { return m_comm.get_request(); }

  private:
    container_type m_buf; //!< 缓冲区
    element_type *m_ptr;
    Channel_communicator m_comm; //!< 与模板无关的实现
};

// 别名
template <typename T> constexpr int alignment_size();

template <int ALIGNMENT>
using Channel_aligned = Channel_impl<aligned_allocator_impl<char, ALIGNMENT>>;

// 使用默认分配器的实例
using Cannel = Channel_impl<std::allocator<char>>;

//! 通道集合类 ChannelSet

/**
   ChannelSet 定义通道类实例的集合，
   用于对一组通道统一调用 start 与 wait 方法。
 */
class ChannelSet {
  public:
    ChannelSet(int nchannel = 8); //!< 构造函数。默认通道数为 8，对应 4 维中向上与向下各 4 个。

    template <typename T>
    int
    append(Channel_impl<T> &c) //!< 向集合中追加通道。通道无法移除。
    {
        return append(c.get_request());
    }

    int start(); //!< 统一启动
    int wait();  //!< 统一等待

  private:
    int
    append(const MPI_Request &r); //!< 添加通道的实现（与模板无关）

    std::vector<MPI_Request> m_array; //!< 各通道持有的 MPI 请求集合。
    std::vector<MPI_Status> m_status; //!< MPI 状态集合。
    unsigned int m_nreq;              //!< 可容纳的通道数。
};
#endif /* _CHANNEL_H_ */
