// Oracle for src/solo/libstdcxx_hash.rs: replays operations on a libstdc++
// std::unordered_map<uint64_t, int> and prints its iteration order.
//   g++ -O1 -o oracle tests/libstdcxx_hash_oracle.cpp && echo "r 30 i 5 i 36 p" | ./oracle
// Operations on stdin: "r N" reserve(N), "i K" m[K], "c" clear(), "p" print keys.
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <unordered_map>
int main() {
    std::unordered_map<uint64_t, int> m;
    std::string op;
    uint64_t v;
    while (std::cin >> op) {
        if (op == "r") { std::cin >> v; m.reserve(v); }
        else if (op == "i") { std::cin >> v; m[v]++; }
        else if (op == "c") { m.clear(); }
        else if (op == "p") {
            for (auto &kv : m) printf("%llu ", (unsigned long long)kv.first);
            printf("| %zu\n", m.bucket_count());
        }
    }
}
