#pragma once

#include <cstdint>
#include <string>
#include <vector>

class Field_G;

// 在分配规范场之前，仅在 MPI 进程 0 上检查一次记录。
std::uint64_t ildg_payload_offset(const std::string &path, const std::vector<int> &shape);
// 所有进程都调用此函数，仅进程 0 提供检查得到的偏移。
void read_ildg_gauge(Field_G &field, const std::string &path, std::uint64_t payload);
