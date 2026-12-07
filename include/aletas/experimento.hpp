// Execução de experimentos a partir de um JSON de configuração (retomável).
#pragma once
#include <string>
#include <vector>

#include "aletas/modelo.hpp"

namespace aletas {

struct ConfigExperimento {
  std::string nome;
  std::vector<std::string> instancias, representacoes, metodos;
  std::vector<int> sementes;
  int orcamento = 300;
  double fracao_busca_local = 0.2;
  int processos = 8;
  int execucoes_paralelas = 4;
  bool intercalar_metodos = false;
  int indice_alvo = 0;
  double F = 0.5, CR = 0.9;
  int fator_populacao = 5;  // N = fator · D
  bool incluir_aleta_original = true;
  static ConfigExperimento ler(const std::string& arquivo);
  std::string dir_saida() const;  // resultados/experimentos/<nome>
};

// Métodos disponíveis: original, aleatoria, de, de_bl, de_cobyqa e cadeias locais (se compiladas).
std::vector<std::string> metodos_disponiveis();

// Roda todas as combinações que ainda não estão em resumo.csv.
void rodar_experimento(const ConfigExperimento& cfg);

// Para cada (instância, representação), valida com passo fino e exporta a melhor aleta
// encontrada pelo método indicado (ou por qualquer método, se vazio).
void exportar_melhores(const ConfigExperimento& cfg, const std::string& metodo);

}  // namespace aletas
