#include "teste.hpp"
#include "aletas/versao.hpp"
#include <nlohmann/json.hpp>
TESTE(json_basico) {
  auto j = nlohmann::json::parse(R"({"a": 1.5})");
  CHECA_PERTO(j["a"].get<double>(), 1.5, 0.0);
}
int main() { return roda_testes(); }
