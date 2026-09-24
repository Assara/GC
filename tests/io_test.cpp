#include "IO/Directory.hpp"
#include "LinearProbeTable.hpp"
#include "VectorSpace/random_state.hpp"
#include "tests/ProcessChecks.hpp"
#include <cassert>
#include <random>

int main() {
    char directory[] = "/tmp/gc-io-test-XXXXXX";
    assert(::mkdtemp(directory));
    const auto path = gc_io::join(directory, "records");
    std::string bytes(200000, 'x');
    for (std::size_t i = 0; i < bytes.size(); ++i)
        bytes[i] = char(i % 251);
    {
        gc_io::output out(path);
        assert(out);
        out.write(bytes.data(), 100000);
        out.flush();
        {
            gc_io::input in(path);
            assert(in.contents() == std::string_view(bytes).substr(0, 100000));
        }
        out.write(bytes.data() + 100000, 100000);
        out.seekp(7);
        out.put('!');
        bytes[7] = '!';
        out.close();
        assert(out);
    }
    {
        gc_io::input in(path);
        assert(in.contents() == bytes);
        std::string copy(bytes.size(), '\0');
        assert(in.read(copy.data(), copy.size()));
        assert(copy == bytes);
        char extra;
        assert(!in.read(&extra, 1));
        assert(in.eof());
    }
    {
        gc_io::output out(path);
        out.close();
        gc_io::input in(path);
        assert(in && in.size() == 0);
        assert(in.peek() == -1);
    }
    {
        gc_io::output out(path);
        out.append("a\nb");
        out.close();
        gc_io::input in(path);
        std::string line;
        assert(in.line(line) && line == "a");
        assert(in.line(line) && line == "b");
        assert(!in.line(line) && in.eof());
    }
    {
        gc_io::output out(path);
        out.fixed_precision(3);
        out.append(1.25, ',', -2.0);
        out.close();
        gc_io::input in(path);
        assert(in.contents() == "1.250,-2.000");
    }
    {
        gc_io::input missing(gc_io::join(directory, "missing"));
        assert(!missing && missing.bad() && !missing.eof());
    }
    assert(test_support::fails(
        [&] {
            gc_io::output out(gc_io::join(directory, "missing/file"));
            out.put('x');
        },
        "unopened"));
    assert(test_support::fails(
        [&] {
            gc_io::output out(path);
            out.seekp(1);
        },
        "out of range"));
    assert(test_support::fails([] { gc_io::number<int>("12x"); }, "invalid numeric"));
    {
        linear_probe_table<std::pair<int, int>, std::vector<int>> table;
        for (int i = 100; i >= 0; --i)
            table[{i, i % 3}].push_back(i);
        assert(table.contains({50, 2}) && !table.contains({101, 2}));
        auto &stable = table.at({50, 2});
        table[{102, 0}].push_back(102);
        assert(stable.front() == 50);
        assert(!table.emplace({50, 2}).second);
        int previous = -1;
        for (const auto &[key, value] : table) {
            assert(key.first > previous);
            previous = key.first;
            assert(value.front() == key.first);
        }
        while (!table.empty()) {
            auto item = table.extract(table.begin());
            assert(!table.contains(item.key()));
        }
    }
    {
        for (std::uint64_t seed : {0, 1, 5489, 999}) {
            VectorSpace::random_state actual(seed);
            std::mt19937_64 expected(seed);
            for (int i = 0; i < 2000; ++i) {
                assert(actual() == expected());
                if (i % 113 == 0) {
                    VectorSpace::random_state loaded;
                    assert(loaded.load(actual.save()));
                    assert(loaded.save() == actual.save());
                    auto copy = actual;
                    for (int j = 0; j < 400; ++j)
                        assert(loaded() == copy());
                }
            }
        }
        VectorSpace::random_state state;
        assert(!state.load("1 2"));
    }
    gc_io::create_directories(gc_io::join(directory, "scratch/a/b"));
    assert(::symlink("/tmp", gc_io::join(directory, "scratch/link").c_str()) == 0);
    gc_io::remove_all(gc_io::join(directory, "scratch"));
    assert(gc_io::is_directory("/tmp"));
    gc_io::remove_all(directory);
}
