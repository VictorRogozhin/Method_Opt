#include <iostream>
#include <vector>
#include <string>
#include <set>
#include <map>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <queue>
#include <optional>
#include <algorithm>
#include <locale>
using namespace std;

const int INF = 1e9;

// ======== INPUT_DATA ========
vector<int> SUPPLY = { 11, 15, 8, 5 };
vector<int> DEMAND = { 6, 8, 10, 5, 10 };
vector<vector<int>> COSTS = {
    {8, 11, 10, 12, 15},
    {7, 10, 19, 17, 11},
    {2, 5, 12, 11, 6},
    {3, 9, 10, 11, 8},
};
// ============================

struct Solution {
    vector<vector<int>> x;
    set<pair<int, int>> basis;
};

struct Potentials {
    vector<optional<int>> u;
    vector<optional<int>> v;
};

int total_cost(const vector<vector<int>>& C, const vector<vector<int>>& X) {
    int sum = 0;
    for (size_t i = 0; i < C.size(); ++i) {
        for (size_t j = 0; j < C[0].size(); ++j) {
            sum += C[i][j] * X[i][j];
        }
    }
    return sum;
}

// Вычисление длины строки с учетом UTF-8 (для правильного выравнивания)
int utf8_len(const string& s) {
    int len = 0;
    for (unsigned char c : s) {
        if ((c & 0xC0) != 0x80) len++;
    }
    return len;
}

// Центрирование строки
string center(const string& s, int w) {
    int len = utf8_len(s);
    if (w <= len) return s;
    int pad_left = (w - len) / 2;
    int pad_right = w - len - pad_left;
    return string(pad_left, ' ') + s + string(pad_right, ' ');
}

// Форматирование влево и вправо
string pad_left(const string& s, int w) {
    int len = utf8_len(s);
    return w > len ? string(w - len, ' ') + s : s;
}

string pad_right(const string& s, int w) {
    int len = utf8_len(s);
    return w > len ? s + string(w - len, ' ') : s;
}

string _sub(int n) {
    string s = to_string(n);
    string res;
    for (char c : s) {
        switch (c) {
        case '0': res += "₀"; break;
        case '1': res += "₁"; break;
        case '2': res += "₂"; break;
        case '3': res += "₃"; break;
        case '4': res += "₄"; break;
        case '5': res += "₅"; break;
        case '6': res += "₆"; break;
        case '7': res += "₇"; break;
        case '8': res += "₈"; break;
        case '9': res += "₉"; break;
        }
    }
    return res;
}

string _format_F_formula(const vector<vector<int>>& C, const vector<vector<int>>& X) {
    vector<string> terms;
    for (size_t i = 0; i < C.size(); ++i) {
        for (size_t j = 0; j < C[0].size(); ++j) {
            if (X[i][j] != 0) {
                terms.push_back(to_string(X[i][j]) + "*" + to_string(C[i][j]));
            }
        }
    }
    string res = "F = ";
    for (size_t i = 0; i < terms.size(); ++i) {
        res += terms[i] + (i + 1 == terms.size() ? "" : " + ");
    }
    res += " = " + to_string(total_cost(C, X));
    return res;
}

string draw_table(const vector<vector<int>>& C, const vector<vector<int>>& X,
    const vector<int>& a, const vector<int>& b, const string& title,
    const optional<Potentials>& potentials = nullopt,
    const optional<vector<vector<optional<int>>>>& deltas = nullopt,
    bool show_zero_alloc = false, bool show_formula = true) {
    int m = a.size(), n = b.size();
    int LEFT = 10;
    int W = 9;
    vector<string> lines;
    lines.push_back(title);

    auto hline = [&]() {
        string s = "+" + string(LEFT, '-') + "+";
        for (int j = 0; j < n; ++j) {
            s += string(W, '-') + "+";
        }
        return s;
        };

    string header1 = pad_right("Базис", LEFT) + "|";
    string header2 = string(LEFT, ' ') + "|";
    for (int j = 0; j < n; ++j) {
        header1 += center("b" + to_string(j + 1), W) + "|";
        header2 += center(to_string(b[j]), W) + "|";
    }

    lines.push_back(hline());
    lines.push_back(header1);
    lines.push_back(header2);
    lines.push_back(hline());

    for (int i = 0; i < m; ++i) {
        string left =


            "a" + to_string(i + 1) + "=" + pad_left(to_string(a[i]), 4);
        string row_c = pad_right(left, LEFT) + "|";
        for (int j = 0; j < n; ++j) {
            row_c += center(to_string(C[i][j]), W) + "|";
        }
        if (potentials && potentials->u.size() > 0) {
            if (potentials->u[i]) row_c += "   u" + _sub(i + 1) + "=" + to_string(*potentials->u[i]);
            else row_c += "   u" + _sub(i + 1) + "=-";
        }
        lines.push_back(row_c);

        string row_x = string(LEFT, ' ') + "|";
        for (int j = 0; j < n; ++j) {
            string cell = (X[i][j] != 0 || show_zero_alloc) ? "(" + to_string(X[i][j]) + ")" : "";
            row_x += center(cell, W) + "|";
        }
        lines.push_back(row_x);
        lines.push_back(hline());
    }

    if (potentials && potentials->v.size() > 0) {
        string vline = pad_right("V:", LEFT) + "|";
        for (int j = 0; j < n; ++j) {
            vline += center(potentials->v[j] ? to_string(*potentials->v[j]) : "-", W) + "|";
        }
        lines.push_back(vline);
    }

    lines.push_back("F = " + to_string(total_cost(C, X)));
    if (show_formula) {
        lines.push_back(_format_F_formula(C, X));
    }

    if (deltas) {
        lines.push_back("ΔC = C - (u⊕v):");
        lines.push_back(hline());
        for (int i = 0; i < m; ++i) {
            string dline = string(LEFT, ' ') + "|";
            for (int j = 0; j < n; ++j) {
                dline += center((*deltas)[i][j] ? to_string(*(*deltas)[i][j]) : "-", W) + "|";
            }
            lines.push_back(dline);
            lines.push_back(hline());
        }
    }

    string result;
    for (const string& l : lines) result += l + "\n";
    return result;
}

struct DSU {
    vector<int> p, r;
    DSU(int n) {
        p.resize(n); r.assign(n, 0);
        for (int i = 0; i < n; ++i) p[i] = i;
    }
    int find(int x) {
        return p[x] == x ? x : (p[x] = find(p[x]));
    }
    bool unite(int a, int b) {
        int ra = find(a), rb = find(b);
        if (ra == rb) return false;
        if (r[ra] < r[rb]) swap(ra, rb);
        p[rb] = ra;
        if (r[ra] == r[rb]) r[ra]++;
        return true;
    }
};

void balance_problem(vector<int>& a, vector<int>& b, vector<vector<int>>& C, string& bal_kind, int& diff) {
    int a_sum = 0, b_sum = 0;
    for (int x : a) a_sum += x;
    for (int x : b) b_sum += x;

    if (a_sum == b_sum) {
        bal_kind = ""; diff = 0;
    }
    else if (a_sum > b_sum) {
        diff = a_sum - b_sum;
        for (auto& row : C) row.push_back(0);
        b.push_back(diff);
        bal_kind = "demand";
    }
    else {
        diff = b_sum - a_sum;
        C.push_back(vector<int>(b.size(), 0));
        a.push_back(diff);
        bal_kind = "supply";
    }
}

set<pair<int, int>> ensure_tree_basis(int m, int n, const vector<vector<int>>& C, set<pair<int, int>> basis) {
    int total_nodes = m + n;
    while (true) {
        DSU dsu(total_nodes);
        for (auto [i, j] : basis) dsu.unite(i, m + j);

        set<int> comps;
        for (int k = 0; k < total_nodes; ++k) comps.insert(dsu.find(k));
        int edges_needed = (m + n - 1) - basis.size();

        if (comps.size() == 1 && edges_needed <= 0) break;

        optional<pair<int, int>> best = nullopt;
        int best_cost = INF;

        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < n; ++j) {
                if (basis.count({ i, j })) continue;
                if (dsu.find(i) != dsu.find(m + j)) {
                    if (C[i][j] < best_cost) {
                        best_cost = C[i][j];
                        best = { i, j };
                    }
                }
            }
        }
        if (!best) {
            for (int i = 0; i < m; ++i) {
                for (int j = 0; j < n; ++j) {
                    if (!basis.count({ i, j }) && C[i][j] < best_cost) {
                        best_cost = C[i][j];


                        best = { i, j };
                    }
                }
            }
        }
        if (!best) break;
        basis.insert(*best);
    }
    return basis;
}

Potentials compute_potentials(int m, int n, const vector<vector<int>>& C, const set<pair<int, int>>& basis) {
    map<string, vector<tuple<string, int, int>>> adj;
    for (auto [i, j] : basis) {
        string rnode = "R" + to_string(i);
        string cnode = "C" + to_string(j);
        adj[rnode].push_back({ cnode, i, j });
        adj[cnode].push_back({ rnode, i, j });
    }

    vector<optional<int>> u(m, nullopt), v(n, nullopt);
    set<string> visited;

    for (auto const& [start, _] : adj) {
        if (visited.count(start)) continue;
        if (start[0] == 'R') {
            u[stoi(start.substr(1))] = 0;
        }
        else {
            v[stoi(start.substr(1))] = 0;
        }

        vector<string> stack = { start };
        visited.insert(start);

        while (!stack.empty()) {
            string node = stack.back();
            stack.pop_back();
            for (auto [nxt, i, j] : adj[node]) {
                if (visited.count(nxt)) continue;
                if (node[0] == 'R') {
                    int ri = stoi(node.substr(1));
                    v[j] = C[ri][j] - (u[ri] ? *u[ri] : 0);
                }
                else {
                    int cj = stoi(node.substr(1));
                    u[i] = C[i][cj] - (v[cj] ? *v[cj] : 0);
                }
                visited.insert(nxt);
                stack.push_back(nxt);
            }
        }
    }
    return { u, v };
}

vector<vector<optional<int>>> reduced_costs(const vector<vector<int>>& C, const Potentials& pots) {
    int m = C.size(), n = C[0].size();
    vector<vector<optional<int>>> R(m, vector<optional<int>>(n, nullopt));
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            if (pots.u[i] && pots.v[j]) {
                R[i][j] = C[i][j] - *pots.u[i] - *pots.v[j];
            }
        }
    }
    return R;
}

Solution method_northwest(vector<int> a, vector<int> b, const vector<vector<int>>& C) {
    int m = a.size(), n = b.size();
    vector<int> s = a, d = b;
    vector<vector<int>> X(m, vector<int>(n, 0));
    int i = 0, j = 0;

    while (i < m && j < n) {
        if (s[i] == 0) { i++; continue; }
        if (d[j] == 0) { j++; continue; }

        int t = min(s[i], d[j]);
        X[i][j] = t;
        s[i] -= t; d[j] -= t;

        if (s[i] == 0 && d[j] == 0) {
            if (j + 1 < n) j++; else i++;
        }
        else if (s[i] == 0) i++;
        else j++;
    }

    set<pair<int, int>> B;
    for (int r = 0; r < m; ++r)
        for (int c = 0; c < n; ++c)
            if (X[r][c] > 0) B.insert({ r, c });

    B = ensure_tree_basis(m, n, C, B);
    return { X, B };
}

vector<pair<int, int>> find_cycle_in_basis(int m, int n, const set<pair<int, int>>& basis, pair<int, int> enter) {
    map<string, vector<string>> graph;
    for (auto [i, j] : basis) {
        string rnode = "R" + to_string(i);
        string cnode = "C" + to_string(j);
        graph[rnode].push_back(cnode);
        graph[cnode].push_back(rnode);
    }

    string start = "R" + to_string(enter.first);
    string target = "C" + to_string(enter.second);
    queue<string> q;
    q.push(start);
    map<string, string> prev;
    prev[start] = "";

    while (!q.empty()) {
        string u = q.front(); q.pop();
        if (u == target) break;
        for (const string& v : graph[u]) {
            if (!prev.count(v)) {
                prev[v] = u;
                q.push(v);
            }
        }
    }
    if (!prev.count(target)) return {};

    vector<string> nodes_path;
    string cur = target;
    while (cur != "") {
        nodes_path.push_back(cur);
        cur = prev[cur];
    }
    reverse(nodes_path.begin(), nodes_path.end());

    vector<pair<int, int>> edges;
    for (size_t k = 0; k < nodes_path.size()


        - 1; ++k) {
        string u = nodes_path[k], v = nodes_path[k + 1];
        int i_idx, j_idx;
        if (u[0] == 'R') {
            i_idx = stoi(u.substr(1)); j_idx = stoi(v.substr(1));
        }
        else {
            i_idx = stoi(v.substr(1)); j_idx = stoi(u.substr(1));
        }
        edges.push_back({ i_idx, j_idx });
    }

    vector<pair<int, int>> cycle = { enter };
    cycle.insert(cycle.end(), edges.begin(), edges.end());
    return cycle;
}

string _format_friend_equations(const vector<vector<int>>& C, const set<pair<int, int>>& basis, const Potentials& pots) {
    string lines;
    for (auto [i, j] : basis) {
        lines += "•    u" + _sub(i + 1) + " + V" + _sub(j + 1) + " = " + to_string(C[i][j]) + "\n";
    }
    return lines;
}

string _format_named_matrix(const string& name, const vector<vector<optional<int>>>& M) {
    if (M.empty()) return name + " = | |";
    int m = M.size(), n = M[0].size();
    vector<int> col_w(n, 1);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < m; ++i) {
            int len = M[i][j] ? to_string(*M[i][j]).length() : 1;
            col_w[j] = max(col_w[j], len);
        }
    }
    string lines = name + " =\n";
    for (int i = 0; i < m; ++i) {
        lines += "| ";
        for (int j = 0; j < n; ++j) {
            string s = M[i][j] ? to_string(*M[i][j]) : "-";
            lines += pad_left(s, col_w[j]) + "  ";
        }
        lines += "|\n";
    }
    return lines;
}

pair<Solution, vector<string>> modi_optimize(const vector<int>& a, const vector<int>& b, const vector<vector<int>>& C, Solution sol) {
    int m = a.size(), n = b.size();
    vector<vector<int>> X = sol.x;
    set<pair<int, int>> basis = sol.basis;
    vector<string> log_blocks;
    int step = 1;

    while (true) {
        basis = ensure_tree_basis(m, n, C, basis);
        Potentials pots = compute_potentials(m, n, C, basis);
        auto R = reduced_costs(C, pots);

        optional<pair<int, int>> best_cell = nullopt;
        int best_val = 0;

        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < n; ++j) {
                if (basis.count({ i, j })) continue;
                if (R[i][j] && *R[i][j] < best_val) {
                    best_val = *R[i][j];
                    best_cell = { i, j };
                }
            }
        }

        string block_title = "Метод потенциалов — шаг " + to_string(step);
        string base_block = draw_table(C, X, a, b, block_title, pots, nullopt, false, true);

        vector<vector<optional<int>>> uv_matrix(m, vector<optional<int>>(n, nullopt));
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < n; ++j)
                if (pots.u[i] && pots.v[j]) uv_matrix[i][j] = *pots.u[i] + *pots.v[j];

        string eq_text = _format_friend_equations(C, basis, pots);
        string Ck_text = _format_named_matrix("C" + _sub(step), uv_matrix);
        string dCk_text = _format_named_matrix("ΔC" + _sub(step), R);

        log_blocks.push_back(base_block + "\nУравнения:\n" + eq_text + "\nМатрицы:\n" + Ck_text + "\n" + dCk_text);

        if (!best_cell) break;

        auto cycle = find_cycle_in_basis(m, n, basis, *best_cell);
        if (cycle.empty()) {
            basis.insert(*best_cell);
            cycle = find_cycle_in_basis(m, n, basis, *best_cell);
            if (cycle.empty()) break;
        }

        vector<int> signs;
        for (size_t k = 0; k < cycle.size(); ++k) signs.push_back(k % 2 == 0 ? 1 : -1);

        int theta = INF;
        vector<pair<int, int>> minus_cells;
        for (size_t k = 0; k < cycle.size(); ++k) {
            if (signs[k] == -1) {
                minus_cells.push_back(cycle[k]);
                theta = min(theta, X[cycle[k].first][cycle[k].second]);
            }
        }
        if (theta == INF) break;

        for (size_t k = 0; k < cycle.size(); ++k) {
            if (signs[k] == 1) X[cycle[k].first][cycle[k].second] += theta;


            else X[cycle[k].first][cycle[k].second] -= theta;
        }

        basis.insert(*best_cell);
        bool removed = false;
        for (auto cand : minus_cells) {
            if (X[cand.first][cand.second] == 0) {
                basis.erase(cand);
                removed = true;
                break;
            }
        }
        if (!removed && !minus_cells.empty()) basis.erase(minus_cells[0]);
        step++;
    }

    Potentials pots = compute_potentials(m, n, C, basis);
    auto R = reduced_costs(C, pots);
    string base_block = draw_table(C, X, a, b, "Метод потенциалов — итоговый план", pots, nullopt, false, true);

    vector<vector<optional<int>>> uv_matrix(m, vector<optional<int>>(n, nullopt));
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j)
            if (pots.u[i] && pots.v[j]) uv_matrix[i][j] = *pots.u[i] + *pots.v[j];

    string eq_text = _format_friend_equations(C, basis, pots);
    string Ck_text = _format_named_matrix("C" + _sub(step), uv_matrix);
    string dCk_text = _format_named_matrix("ΔC" + _sub(step), R);

    string final_block = base_block + "\nУравнения:\n" + eq_text + "\nМатрицы:\n" + Ck_text + "\n" + dCk_text;

    vector<pair<int, int>> alt_zeros;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            if (!basis.count({ i, j }) && R[i][j] && *R[i][j] == 0) alt_zeros.push_back({ i + 1, j + 1 });
        }
    }
    if (!alt_zeros.empty()) {
        final_block += "\nАльтернативные оптимальные клетки (вне базиса, ΔC=0): ";
        for (size_t k = 0; k < alt_zeros.size(); ++k) {
            final_block += "(i=" + to_string(alt_zeros[k].first) + ", j=" + to_string(alt_zeros[k].second) + ")" + (k + 1 == alt_zeros.size() ? "" : ", ");
        }
    }
    log_blocks.push_back(final_block);

    return { {X, basis}, log_blocks };
}

void solve_and_print(vector<int> a0, vector<int> b0, vector<vector<int>> C0) {
    string bal_kind;
    int diff;
    balance_problem(a0, b0, C0, bal_kind, diff);

    if (!bal_kind.empty()) {
        cout << "Внимание: задача несбалансирована. Добавлена фиктивная "
            << (bal_kind == "supply" ? "строка" : "колонка")
            << " на " << diff << " единиц с нулевыми тарифами.\n\n";
    }

    Solution sol_nw = method_northwest(a0, b0, C0);
    cout << draw_table(C0, sol_nw.x, a0, b0, "Начальный план: Метод северо-западного угла") << "\n";
    cout << "\n" << string(50, '=') << "\n\n";

    auto [final_sol, logs] = modi_optimize(a0, b0, C0, sol_nw);
    for (const string& block : logs) cout << block << "\n\n";

    cout << "Оптимальный план (построчно):\n[";
    for (size_t i = 0; i < final_sol.x.size(); ++i) {
        for (size_t j = 0; j < final_sol.x[0].size(); ++j) {
            cout << final_sol.x[i][j] << ((i == final_sol.x.size() - 1 && j == final_sol.x[0].size() - 1) ? "" : ", ");
        }
    }
    cout << "]\nМинимальная стоимость F* = " << total_cost(C0, final_sol.x) << "\n";
}

int main() {
    setlocale(LC_CTYPE, "Russian");
    solve_and_print(SUPPLY, DEMAND, COSTS);
    return 0;
}