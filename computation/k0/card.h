#pragma once
#include <stdint.h>
struct alignas(16) Card {uint32_t p[8];};
struct alignas(16) Span {uint32_t base,end,unused,high;};
struct alignas(16) Offsets {uint32_t m[8];};
constexpr uint32_t CID_MASK=(1u<<21)-1, YIELD_LIMIT=1074132205u, NUM_Q=9399050u;
constexpr uint64_t CARD_BYTES=uint64_t(YIELD_LIMIT)*32;
